module IgSNPer
    export VariantRecord, extract_coordinates, query_to_df
    export join_and_report_missing, execute_call, vcf_region
    export create_records, extract_sam_info, exclude_ranges, ins2nt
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
    using ArgParse
    using Random

    # Create run directory if it doesn't exist
    const RUN_DIR = "run"
    mkpath(RUN_DIR)

    include("FileIO.jl")
    include("Types.jl")
    include("SequenceOps.jl")
    include("FrequencyAnalysis.jl")
    include("SAMRecords.jl")
    include("VariantRecords.jl")
    include("SystemOps.jl")
    include("VariantClassification.jl")

    using .FileIO
    using .Types
    using .SequenceOps
    using .FrequencyAnalysis
    using .VariantRecords
    using .SAMRecords
    using .SystemOps
    using .VariantClassification

    """
    Generate a file path inside the run directory
    """
    function run_path(filename::String)
        return joinpath(RUN_DIR, filename)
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
                default = 0.0001
                arg_type = Float64
            "--num_mutations", "-n"
                help = "Number of mutations to introduce in the query sequences"
                arg_type = Int
                default = 1
            "--aggtsv", "-a"
                help = "Save aggregated TSV variant data for the alleles"
                arg_type = String
        end
        return parse_args(args, s)
    end

    function real_main(args=[])
        parsed_args = parse_commandline(args)
        json_data = FileIO.load_config(parsed_args["json"])
        input_fasta = parsed_args["fasta"]
        input_tsv = parsed_args["tsv"]
        output_tsv = parsed_args["output"]
        agg_tsv = parsed_args["aggtsv"]
        threshold = parsed_args["frequency"]
        mutations = parsed_args["num_mutations"]

        query = FileIO.read_sequence_file(input_fasta)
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
                    mutated_seq = SequenceOps.mutate_sequence(seq, mutations)
                    new_name = name * "_MUT_$(cigar_like(mutated_seq, seq))"
                    push!(new_query, (new_name, mutated_seq))
                end
            end

            # Append mutated sequences to the original query
            append!(query, new_query)
        end
        query = vcat(query)
        coordinates = FileIO.read_coordinates_file(input_tsv)
        chromosomes, start_coords, stop_coords = Types.extract_coordinates(String.(coordinates.coordinates))
        coordinates[!, :chromosome] = chromosomes
        coordinates[!, :start_coord] = start_coords
        coordinates[!, :stop_coord] = stop_coords
        start_coords = Dict(eachrow(coordinates[:,[:gene,:start_coord]]))

        df_joined = Types.join_and_report_missing(coordinates, query)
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

            # Write files to run directory
            group_name = run_path("$(key.gene)_group.tsv")
            reference_name = run_path("$(key.gene)_reference.fa")
            query_name = run_path("$(key.gene)_query.fa")
            variants_name = run_path("$(key.gene)_variants.tsv")

            CSV.write(group_name, group, delim='\t')
            vcf_name, sam_name = vcf_region(group, key, json_data)
            aln_name, aln_query, aln_ref, aln_pos = realign_to_reference(query_name, reference_name)
            sam_records = FileIO.read_alignment_file(sam_name)
            vcf_records = FileIO.read_variants_file(vcf_name)
            @info "Scoring region for $(key.gene)..."
            scored = VariantClassification.score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, start_coords)
            push!(grouped_scores, scored)
            CSV.write(variants_name, scored, delim='\t')
        end
        all_variants_df = vcat(grouped_scores...)
        transform!(all_variants_df, :allele_name => ByRow(x -> split(x, '*')[1]) => :gene)
        # Aggregate found variants in TSV
        if agg_tsv !== nothing
            @info "Aggregating found variants in $agg_tsv"
            CSV.write(agg_tsv, all_variants_df, delim='\t')
        end
        common_df = VariantClassification.classify_variants(all_variants_df, threshold=threshold)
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