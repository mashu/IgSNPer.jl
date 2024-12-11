module IgSNPer
    export VariantRecord, read_fasta, read_tsv, extract_coordinates, query_to_df
    export join_and_report_missing, execute_call, vcf_region, realign_to_reference, load_json_file
    export read_sam, read_vcf, create_records, extract_sam_info, exclude_ranges, ins2nt
    export extract_groups_and_subgroups, has_common, score_region, remove_common_keys!, classify_variants
    export mutate_sequence, cigar_like
    using FASTX
    using CSV
    using DataFrames
    using BioAlignments
    using BioSequences
    using VariantCallFormat
    using CodecZlib
    using XAM
    using JSON
    using CSV
    using ArgParse
    using Random

    struct VariantRecord
        rsid::String
        ref::String
        alt::Vector{String}
        info::Dict{String, String}
        pos::Int
    end

    function read_fasta(filepath::String)
        records = Vector{Tuple{String, String}}()
        for record in open(FASTA.Reader, filepath)
            push!(records, (FASTA.description(record), FASTA.sequence(record)))
        end
        return records
    end

    function read_tsv(filepath::String)
        return DataFrame(CSV.File(filepath; delim='\t'))
    end

    function extract_coordinates(region_str::AbstractString)
        pattern = r"(.+):(\d+)-(\d+)"
        m = match(pattern, region_str)

        if m === nothing
            return nothing
        else
            chromosome = m.captures[1]
            start_coord, stop_coord = parse(Int, m.captures[2]), parse(Int, m.captures[3])
            return chromosome, start_coord, stop_coord
        end
    end

    function extract_coordinates(coordinates::Vector{String})
        chromosomes = String[]
        start_coords = Int[]
        stop_coords = Int[]
        for region_str in coordinates
            chr, start, stop = extract_coordinates(region_str)
            push!(chromosomes, chr)
            push!(start_coords, start)
            push!(stop_coords, stop)
        end
        return chromosomes, start_coords, stop_coords
    end

    function query_to_df(alleles, sequences)
        genes = [split(allele, '*')[1] for allele in alleles]
        df = DataFrame(allele=alleles, sequence=sequences, gene=genes)
        return df
    end

    function join_and_report_missing(coordinates::DataFrame, query::Vector{Tuple{String, String}})
        query_df = query_to_df(first.(query), last.(query))

        joined = sort(rightjoin(coordinates, query_df, on=:gene), :gene)

        not_found = filter(row -> ismissing(row.coordinates), joined)

        if nrow(not_found) > 0
            missing_genes = join(unique(not_found.gene), ", ")
            @warn "The following genes present in query were not found in coordinates:"
            @warn missing_genes
        else
            @info "All genes present in query were found in coordinates."
        end

        return joined
    end

    function execute_call(cmd::String)
        @info "Executing command: $cmd"
        if Sys.which("sh") === nothing
            @warn "The 'sh' shell is not available on this system. Command cannot be executed."
            return false
        end
        try
            run(`sh -c $cmd`)
        catch e
            @error "Failed to execute command: $cmd. Error: $e"
            return false
        end
        return true
    end

    function load_json_file(filepath::String)
        open(filepath, "r") do file
            json_dict = JSON.parse(file)
            return json_dict
        end
    end

    function vcf_region(group, key, assembly_to_files)
        Sys.which("samtools") === nothing && error("samtools is not available on this system.")
        Sys.which("bwa") === nothing && error("bwa is not available on this system.")
        Sys.which("bcftools") === nothing && error("bcftools is not available on this system.")
        vcf_path, fasta_path, chromosome_names = assembly_to_files["$(key.assembly)"]
        chromosome_name = chromosome_names[key.chromosome]
        reference_name = "$(key.gene)_reference.fa"
        query_name = "$(key.gene)_query.fa"
        sam_name = "$(key.gene)_alignment.sam"
        @info "Extracting reference sequence for $(key.gene) in region $(key.chromosome):$(key.start_coord)-$(key.stop_coord)"
        cmd = "samtools faidx $(fasta_path) $(chromosome_name):$(key.start_coord)-$(key.stop_coord) > $reference_name"
        execute_call(cmd)
        cmd = "bwa index $reference_name"
        execute_call(cmd)
        @info "Writing query sequences to $query_name"
        open(query_name, "w") do io
            for row in eachrow(group)
                write(io, ">", row.allele, "\n", row.sequence, "\n")
            end
        end
        cmd = "bwa mem $reference_name $query_name > $sam_name"
        execute_call(cmd)

        @info "Extracting possible variants for a gene $(key.gene) in region $(key.chromosome):$(key.start_coord)-$(key.stop_coord)"
        vcf_name = "$(key.gene)_dbSNP.vcf"
        cmd = "bcftools view -r $(chromosome_name):$(key.start_coord)-$(key.stop_coord) $vcf_path > $vcf_name"
        execute_call(cmd)
        return vcf_name, sam_name
    end

    function exclude_ranges(seq::String, ranges::Vector{UnitRange{Int64}})
        sort!(ranges, by=x->minimum(x))
        included_elements = []
        current_index = 1

        for range in ranges
            start_index, end_index = minimum(range), maximum(range)
            for i in current_index:(start_index - 1)
                push!(included_elements, seq[i])
            end
            current_index = end_index + 1
        end
        push!(included_elements, seq[current_index:end]...)
        return join(included_elements)
    end

    function ins2nt(query_seq, ref_seq)
        insertions = findall(r"[\-]+", ref_seq)
        insertions_nt = Vector{Tuple{Int,String}}()
        for ins in insertions
            push!(insertions_nt, (minimum(ins), query_seq[ins]))
        end
        return insertions_nt, exclude_ranges(query_seq, insertions), exclude_ranges(ref_seq, insertions)
    end

    function realign_to_reference(query_file::String, ref_file::String)
        scoremodel = AffineGapScoreModel(EDNAFULL, gap_open=-50, gap_extend=-1)
        aligned_name = Vector{String}()
        aligned_query = Vector{String}()
        aligned_ref = Vector{String}()
        aligned_var = Vector{Vector{Tuple{Int,String}}}()
        query_records = read_fasta(query_file)
        ref_seq = uppercase.(last(first(read_fasta(ref_file))))
        ref_length = length(ref_seq)
        for (query_name, query_record) in query_records
            query_seq = String(reverse_complement(LongDNA{4}(query_record)))
            # Alignment
            aln = alignment(pairalign(SemiGlobalAlignment(), query_seq, ref_seq, scoremodel))
            @info "Realigned query: $query_name\n$aln"
            query_alignments = Vector{typeof(query_seq)}()
            ref_alignments = Vector{typeof(ref_seq)}()
            for (s, r) in collect(aln)
                push!(query_alignments, "$s")
                push!(ref_alignments, "$r")
            end
            # General vector with the variation
            variation_pos = Vector{Tuple{Int, String}}()
            # Handle insertions in reference when query is longer
            if length(ref_alignments) > length(filter(x->x != "-", ref_alignments))
                insertion_nts, updated_query, updated_ref = ins2nt(join(query_alignments), join(ref_alignments))
                for (pos, ins_nt) in insertion_nts
                    push!(variation_pos, (pos, ins_nt))
                end
                # We can update alignments because these disturb the ref length
                query_alignments = updated_query
                ref_alignments = updated_ref
            end
            # Handle insertions in query when reference is longer
            if length(query_alignments) >  length(filter(x->x != "-", query_alignments))
                insertion_nts, updated_ref, updated_query = ins2nt(join(ref_alignments), join(query_alignments))
                for (pos, ins_nt) in insertion_nts
                    if (pos > 1) && (pos+length(ins_nt) < ref_length) # test if the insertion is not at the beginning or at the end and if that's the case add gaps individualy
                        push!(variation_pos, (pos, "-"^length(ins_nt)))
                    else
                        # Gaps are added invidiually if this occurs at 5' or 3' end as we assume edge cases are real
                        for (i, nt) in enumerate(ins_nt)
                            push!(variation_pos, (pos+i-1, "-")) # Minus one as this is at current position
                        end
                    end
                end
                # We cannot update the alignments as these do not disturb the lengths
            end
            # Handle single position variation that are not gaps
            @assert length(query_alignments) == length(ref_alignments) "At this points alignments must be the same lengths"
            for (i, (q, r)) in enumerate(zip(uppercase.(query_alignments), uppercase.(ref_alignments)))
                if (q != r) & (q != "-") & (r != "-")
                    push!(variation_pos, (i, "$q"))
                end
            end
            push!(aligned_name, query_name)
            push!(aligned_query, join(query_alignments))
            push!(aligned_ref, join(ref_alignments))
            push!(aligned_var, variation_pos)
        end
        return aligned_name, aligned_query, aligned_ref, aligned_var
    end

    function read_sam(filepath::String)
        sam_records = Vector{SAM.Record}()
        for record in SAM.Reader(open(filepath, "r"))
            push!(sam_records, record)
        end
        return sam_records
    end

    function read_vcf(filepath::String)
        vcf_io = endswith(filepath, ".gz") ? GzipDecompressorStream(open(filepath, "r")) : open(filepath, "r")
        vcf = VCF.Reader(vcf_io)
        variants = Vector{VCF.Record}()
        for record in vcf
            push!(variants, record)
        end
        return variants
    end

    function create_records(vcf_records)
        custom_records = Vector{VariantRecord}()
        for record in vcf_records
            # Handle single position deletions
            ref = VCF.ref(record)
            alt = VCF.alt(record)
            pos = VCF.pos(record)
            info = VCF.hasinfo(record) == true ? Dict(VCF.info(record)) : Dict{String, String}()
            if haskey(info, "VC") && (info["VC"] == "DEL")  # Handle only deletions where the reference shorter than the alternative
                @info "Found deletion at position $pos for rs$(VCF.id(record))"
                # Update reference and alternative sequences with the deletion and gaps
                gaps = map(x->length(ref) - length(x), alt)
                alt = rpad.(alt, length(ref), '-')
                alt = [alt[i][end-gaps[i]+1:end] for i in eachindex(alt)]
                new_ref = ref[end-gaps[1]+1:end]
                offset = length(ref) - length(new_ref)
                ref = new_ref
                pos += offset
            end
            custom_record = VariantRecord(
                length(record.id) != 0 ? join(VCF.id(record),';') : "NA",
                ref,
                alt,
                info,
                pos
            )
            push!(custom_records, custom_record)
        end
        return custom_records
    end

    function extract_sam_info(sam_records)
        aligned_sequences = Vector{Vector{DNA}}()
        positions = Int[]
        sequence_names = String[]
        for record in sam_records
            push!(aligned_sequences, collect(SAM.sequence(record)))
            refname = SAM.hasrefname(record) ? SAM.refname(record) : "NA"
            coordinates = extract_coordinates(refname)
            start = coordinates === nothing ? 0 : coordinates[2]
            if start == 0
                @warn "Reference name in VCF file does not match expected pattern: $refname"
            end
            push!(positions, start)
            push!(sequence_names, SAM.tempname(record))
        end
        return aligned_sequences, positions, sequence_names
    end

    function extract_groups_and_subgroups(data_str::String)
        groups_and_subgroups = Dict{String, Vector{Float64}}()
        group_matches = split(data_str, "|")

        for group_match in group_matches
            # Extract the group name and its subgroups using regular expressions
            regex_pattern = r"([^:]+):(.+)"
            match_result = match(regex_pattern, group_match)

            if match_result !== nothing
                group_name = match_result.captures[1]
                subgroup_str = match_result.captures[2]
                subgroups = split(subgroup_str, ",")
                # Convert subgroups to Float64 or 0
                parsed_subgroups = [v == "." || isempty(v) ? 0.0 : parse(Float64, v) for v in subgroups]
                groups_and_subgroups[group_name] = parsed_subgroups
            end
        end
        return groups_and_subgroups
    end

    function has_common(groups, ref, alt, variant_nt; threshold=0.0001)
        any((c >= threshold) && (v == variant_nt) for (v, c) in zip([ref, alt...], groups))
    end

    # Dataset sizes to correct threshold
    const datasets = Vector{Tuple{String,Int}}(
        [
        ("1000Genomes", 2504),
        ("GnomAD", 71702),
        ("ExAC", 60706),
        ("TOPMED", 158000),
        ("TOMMO", 8380),
        ("dbGaP_PopFreq", 1000000),
        ("KOREAN", 1465)]
    )
    const datasets_dict = Dict(datasets)
    const reference_size = minimum(last.(datasets))
    # Effetively other datasets are adjusted to contain as many minimum donors as the largest dataset
    function adjust_threshold(base_threshold, dataset)
        if dataset == "-"
            @warn "No dataset provided - skipping"
            return 0 # But this is already rsUNK
        end
        if dataset == "COMMON" || dataset == "Assembly"
            return 0 # We always accept these SNPs
        end
        return base_threshold
        #return base_threshold * (reference_size/datasets_dict[dataset])
        # if dataset != "1000Genomes"
        #     return base_threshold
        # end
        # t = datasets[dataset]
        # return (3/2504) * (reference_size/t) # For 1000Genomes we adjust the threshold to have 3 donors
    end
    function score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, gene_start; threshold=0.0001)
        # Use custom records so gaps match dashes
        variant_records = create_records(vcf_records)
        @info "Number of SAM records: $(length(sam_records))"
        aligned_sequences, aligned_positions, aligned_names = extract_sam_info(sam_records)

        variant_rows = []
        for j in eachindex(sam_records)
            variants = aln_pos[j]
            query_name = aligned_names[j]
            @info "Query name $query_name"
            gene_name = first(split(query_name, "*"))  # This needs to be done via some wrapper checking that this parses safely
            genomic_position = gene_start[gene_name] # Fix the issue with unmapped SAM records
            aligned_positions[j] != genomic_position && (@warn "Genomic position mismatch for $query_name: $aligned_positions[j] vs $genomic_position")
            @info "Genomic position $genomic_position"
            # If there is no single variant associated with this sequence, then it's the same as the reference
            if length(variants) == 0
                push!(variant_rows, (query_name, "", "", "Assembly", 0, genomic_position, "", "", "", [1.0], String(aln_query[j]), String(aln_ref[j])))
                @info "Assembly sequence - no variants found for $query_name"
            else
                # Iterate variants for each position
                for (variant_pos, variant_nt) in variants
                    # Filter only to the variants for the same position
                    vcf_vars = filter(x->x.pos == variant_pos + genomic_position-1, variant_records)
                    variant_found = false
                    # Iterate variants for the same position
                    for vcf_var in vcf_vars
                        ref = vcf_var.ref
                        alt = vcf_var.alt
                        info = vcf_var.info
                        # Skip no suitable variants
                        if !haskey(info, "FREQ") || !haskey(info, "RS")
                            @warn "No required filed FREQ or RS for $(vcf_var.rsid) at $(vcf_var.pos) ($variant_pos) - skipping"
                            continue
                        end
                        # Allow for missing dbSNPBuildID field, not to classify valid rsid as unknown
                        info["dbSNPBuildID"] = get(info, "dbSNPBuildID", "")

                        # Extract groups
                        groups = extract_groups_and_subgroups(info["FREQ"])

                        uncommon_variant_found = []
                        dataset_found = false
                        # Iterate datasets for this variant
                        #for dataset in ["GnomAD", "ExAC", "TOPMED", "TOMMO", "dbGaP_PopFreq", "KOREAN", "1000Genomes"] #, "SGDP_PRJ"]
                        for dataset in ["GnomAD", "ExAC", "TOPMED", "TOMMO", "dbGaP_PopFreq", "KOREAN", "1000Genomes"] #, "SGDP_PRJ"]
                            if haskey(groups, dataset)
                                adjusted_threshold = adjust_threshold(threshold, dataset)
                                if has_common(groups[dataset], ref, alt, variant_nt, threshold=adjusted_threshold)
                                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", dataset, variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups[dataset], String(aln_query[j]), String(aln_ref[j])))
                                    dataset_found = true
                                    variant_found = true
                                    break
                                else
                                    push!(uncommon_variant_found, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", dataset, variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups[dataset], String(aln_query[j]), String(aln_ref[j])))
                                    variant_found = true
                                end
                            end
                        end
                        if haskey(info, "COMMON")
                            push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "COMMON", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, ones(length(alt)+1), String(aln_query[j]), String(aln_ref[j])))
                            dataset_found = true
                            variant_found = true
                        end
                        if dataset_found == true
                            # No need to add more rows with the same rsid given that we have already found it
                            break
                        elseif length(uncommon_variant_found) > 0
                            push!(variant_rows, first(uncommon_variant_found))
                        end
                    end # End of for loop for vcf_vars
                    if variant_found == false
                        @info "No variant found for $query_name at position $variant_pos"
                        push!(variant_rows, (query_name, "rsUNK", "-", "-", variant_pos, variant_pos + genomic_position-1, variant_nt, "-", "-", [0.0], String(aln_query[j]), String(aln_ref[j])))
                    end
                end # End of for loop for variant_pos
            end
        end
        var_df = DataFrame(variant_rows, ["allele_name","rsid","dbSNP", "evidence", "aln_pos","genome_pos","query_variant","vcf_ref","vcf_alt","freq","aln_query","aln_ref"])
        return var_df
    end

    function remove_common_keys!(uncommon, common)
        for key in keys(common)
            if haskey(uncommon, key)
                delete!(uncommon, key)
            end
        end
    end

    function classify_variants(all_variants_df::DataFrame; threshold::Float64=0.0001)
        common_rows = []
        for group in groupby(all_variants_df, :allele_name)
            uncommons = Dict{Int, String}()
            commons = Dict{Int, String}()
            for row in eachrow(group)
                for (v, c) in zip([row.vcf_ref, row.vcf_alt...], row.freq)
                    adjusted_threshold = adjust_threshold(threshold, row.evidence)
                    if ((v == row.query_variant) && (c >= adjusted_threshold))
                         # Only one SNP per position when dececided if its common or uncommon
                        if !haskey(commons, row.aln_pos)
                            commons[row.aln_pos] = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
                        end
                    else#if (v == row.query_variant)
                        # Only one SNP per position when dececided if its common or uncommon
                        if !haskey(uncommons, row.aln_pos)
                            uncommons[row.aln_pos] = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
                        end
                    end
                end
            end
            # Sort
            uncommons = sort(uncommons)
            commons = sort(commons)
            # Filter out common variants if they end-up in both categories
            remove_common_keys!(uncommons, commons)
            # Join the results
            uncommons_str = join(values(uncommons),";")
            uncommon_length = length(uncommons)
            commons_str = join(values(commons),';')
            push!(common_rows, (group.allele_name[1], uncommon_length, uncommons_str, length(commons), commons_str))
        end
        common_df = DataFrame(common_rows,[:allele_name, :uncommon, :uncommon_str, :common, :common_str])

        return common_df
    end

    function mutate_sequence(sequence::String, num_mutations::Int)
        nucleotides = ['A', 'C', 'G', 'T']
        mutable_sequence = collect(sequence)
        seq_length = length(mutable_sequence)
        if num_mutations < 1 || num_mutations > seq_length
            error("Number of mutations is out of valid range.")
        end

        positions = randperm(seq_length)[1:num_mutations]
        for pos in positions
            original_nucleotide = mutable_sequence[pos]
            possible_mutations = filter(n -> n != original_nucleotide, nucleotides)
            new_nucleotide = rand(possible_mutations)
            mutable_sequence[pos] = new_nucleotide
        end
        return String(mutable_sequence)
    end

    function cigar_like(query::String, ref::String)
        cigar = Vector{String}()
        query_rev = String(reverse_complement(LongDNA{4}(query)))
        ref_rev = String(reverse_complement(LongDNA{4}(ref)))
        for (i,(q,r)) in enumerate(zip(query_rev, ref_rev))
            if q != r
                push!(cigar, "$(i)$(q)") # Position must be +1 because its 1-based
            end
        end
        join(cigar, "_")
    end

    function parse_commandline(args)
        s = ArgParseSettings()
        @add_arg_table! s begin
            "fasta"
                help = "FASTA file with query sequences"
                required = true
            "tsv"
                help = "TSV file with coordintes for genes"
                required = true
            "output"
                help = "TSV file to save results to"
                required = true
            "--json"
                help = "JSON file with a map of additional files to process"
                default = "mapping.json"
            "--frequency", "-f"
                help = "Minimum base frequency for a variant to be considered common"
                default = 0.0001 #3/1465
                arg_type = Float64
            "--num_mutations", "-n"
                help = "Number of mutations to introduce in the query sequences"
                arg_type = Int
                default = 1
        end
        return parse_args(args, s)
    end

    function real_main(args=[])
        parsed_args = parse_commandline(args)
        json_data = load_json_file(parsed_args["json"])
        input_fasta = parsed_args["fasta"]
        input_tsv = parsed_args["tsv"]
        output_tsv = parsed_args["output"]
        threshold = parsed_args["frequency"]
        mutations = parsed_args["num_mutations"]

        query = read_fasta(input_fasta)
        if length(query) == 0
            error("No sequences found in the input FASTA file.")
            exit(1)
        end
        new_query = Vector{Tuple{String, String}}()
        if (mutations > 0)
            # Group sequences by gene
            gene_groups = Dict{String, Vector{Tuple{String, String}}}()
            for (name, seq) in query
                gene = split(name, '*')[1]  # Extract gene name
                if !haskey(gene_groups, gene)
                    gene_groups[gene] = Tuple{String, String}[]
                end
                push!(gene_groups[gene], (name, seq))
            end
            # Mutate sequences per gene
            for (gene, sequences) in gene_groups
                @info sequences
                for (name, seq) in sequences
                    @info "Mutating sequence $name (gene $gene) x $mutations times..."
                    mutated_seq = mutate_sequence(seq, mutations)
                    new_name = name * "_MUT_$(cigar_like(mutated_seq, seq))"
                    push!(new_query, (new_name, mutated_seq))
                end
            end

            # Append mutated sequences to the original query
            append!(query, new_query)
        end
        query = vcat(query)
        coordinates = read_tsv(input_tsv)
        chromosomes, start_coords, stop_coords = extract_coordinates(String.(coordinates.coordinates))
        coordinates[!, :chromosome] = chromosomes
        coordinates[!, :start_coord] = start_coords
        coordinates[!, :stop_coord] = stop_coords
        start_coords = Dict(eachrow(coordinates[:,[:gene,:start_coord]]))

        df_joined = join_and_report_missing(coordinates, query)
        grouped = groupby(df_joined, [:assembly, :chromosome, :start_coord, :stop_coord, :gene])
        grouped_keys = keys(grouped)
        grouped_scores = []
        for i in eachindex(grouped_keys)
            key = grouped_keys[i]
            if ismissing(key.assembly)
                @info "No assembly for $key - skipping"
                continue
            end
            group = grouped[key]
            @info "Subsetting region for $(key.gene)..."
            group_name = "$(key.gene)_group.tsv"
            CSV.write(group_name, group, delim='\t')
            reference_name = "$(key.gene)_reference.fa"
            query_name = "$(key.gene)_query.fa"
            variants_name = "$(key.gene)_variants.tsv"
            vcf_name, sam_name = vcf_region(group, key, json_data)
            aln_name, aln_query, aln_ref, aln_pos = realign_to_reference(query_name, reference_name)
            sam_records = read_sam(sam_name)
            vcf_records = read_vcf(vcf_name)
            @info "Scoring region for $(key.gene)..."
            scored = score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, start_coords)
            push!(grouped_scores, scored)
            CSV.write(variants_name, scored, delim='\t')
        end
        all_variants_df = vcat(grouped_scores...)
        transform!(all_variants_df, :allele_name => ByRow(x -> split(x, '*')[1]) => :gene)

        common_df = classify_variants(all_variants_df, threshold=threshold)
        sort!(common_df, :uncommon, rev=true)
        @info "Writing output to $output_tsv"
        CSV.write(output_tsv, common_df, delim='\t')
    end

    function julia_main()::Cint
        try
            real_main(ARGS)
        catch
            Base.invokelatest(Base.display_error, Base.catch_stack())
            return 1
        end
        return 0
    end
end
