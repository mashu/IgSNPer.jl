module IgSNPer
    export VariantRecord, read_fasta, read_tsv, extract_coordinates, query_to_df
    export join_and_report_missing, execute_call, vcf_region, realign_to_reference
    using FASTX
    using CSV
    using DataFrames
    using BioAlignments
    using BioAlignments.BioSequences: DNAAlphabet, LongDNA, LongSequence, reverse_complement

    grch37 = "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.fna.gz"
    grch38 = "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"

    assembly_to_files = Dict(
        37 => (
            "data/GCF_000001405.25.gz",
            "data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz",
            Dict(
                "1" => "NC_000001.10",
                "2" => "NC_000002.11",
                "3" => "NC_000003.11",
                "4" => "NC_000004.11",
                "5" => "NC_000005.9",
                "6" => "NC_000006.11",
                "7" => "NC_000007.13",
                "8" => "NC_000008.10",
                "9" => "NC_000009.11",
                "10" => "NC_000010.10",
                "11" => "NC_000011.9",
                "12" => "NC_000012.11",
                "13" => "NC_000013.10",
                "14" => "NC_000014.8",
                "15" => "NC_000015.9",
                "16" => "NC_000016.9",
                "17" => "NC_000017.10",
                "18" => "NC_000018.9",
                "19" => "NC_000019.9",
                "20" => "NC_000020.10",
                "21" => "NC_000021.8",
                "22" => "NC_000022.10",
                "X" => "NC_000023.10",
                "Y" => "NC_000024.9"
            )
        ),
        38 => (
            "data/GCF_000001405.40.gz",
            "data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz",
            Dict(
                "1" => "NC_000001.11",
                "2" => "NC_000002.12",
                "3" => "NC_000003.12",
                "4" => "NC_000004.12",
                "5" => "NC_000005.10",
                "6" => "NC_000006.12",
                "7" => "NC_000007.14",
                "8" => "NC_000008.11",
                "9" => "NC_000009.12",
                "10" => "NC_000010.11",
                "11" => "NC_000011.10",
                "12" => "NC_000012.12",
                "13" => "NC_000013.11",
                "14" => "NC_000014.9",
                "15" => "NC_000015.10",
                "16" => "NC_000016.10",
                "17" => "NC_000017.11",
                "18" => "NC_000018.10",
                "19" => "NC_000019.10",
                "20" => "NC_000020.11",
                "21" => "NC_000021.9",
                "22" => "NC_000022.11",
                "X" => "NC_000023.11",
                "Y" => "NC_000024.10"
            )
        )
    )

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

    function vcf_region(group, key)
        Sys.which("samtools") === nothing && error("samtools is not available on this system.")
        Sys.which("bwa") === nothing && error("bwa is not available on this system.")
        Sys.which("bcftools") === nothing && error("bcftools is not available on this system.")
        vcf_path, fasta_path, chromosome_names = assembly_to_files[key.assembly]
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

    function realign_to_reference(query_file::String, reference_file::String)
        scoremodel = AffineGapScoreModel(EDNAFULL, gap_open=-50, gap_extend=-1);
        reference_record = first(FASTA.Reader(open(reference_file)))
        reference_seq = FASTA.sequence(reference_record)
        aligned_queries = Vector{LongSequence{DNAAlphabet{4}}}()

        for query_record in FASTA.Reader(open(query_file))
            query_seq = reverse_complement(LongDNA{4}(FASTA.sequence(query_record)))
            alignment_result = pairalign(SemiGlobalAlignment(), query_seq,reference_seq, scoremodel)
            aligned_sequence = LongDNA{4}([c[2] for c in BioAlignments.alignment(alignment_result)])
            push!(aligned_queries, aligned_sequence)
        end

        return aligned_queries
    end
end
