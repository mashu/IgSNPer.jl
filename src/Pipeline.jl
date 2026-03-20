"""
Pipeline construction using SimplePipelines for shell tool orchestration.

Replaces the ad-hoc `execute_call` / `vcf_region` approach with declarative
pipelines that have file dependencies, make-like freshness, and parallel execution.
"""

using SimplePipelines

export build_gene_pipeline, process_gene_group, check_tools

const RUN_DIR = Ref("run")

"""
    run_path(filename) -> String

Generate a file path inside the run directory.
"""
run_path(filename::AbstractString) = joinpath(RUN_DIR[], filename)

"""
    check_tools()

Verify that required external tools (samtools, bwa, bcftools) are available.
"""
function check_tools()
    for tool in ("samtools", "bwa", "bcftools")
        Sys.which(tool) === nothing && error("Required tool not found: $tool")
    end
end

"""
    write_query_fasta(filepath, group) -> String

Write query sequences from a DataFrame group to a FASTA file.
Returns the filepath for pipeline chaining.
"""
function write_query_fasta(filepath::AbstractString, group)
    open(filepath, "w") do io
        for row in eachrow(group)
            write(io, ">", row.allele, "\n", row.sequence, "\n")
        end
    end
    filepath
end

"""
    build_gene_pipeline(gene, chromosome, start_coord, stop_coord,
                        fasta_path, vcf_path, chromosome_name) -> Pipeline

Build a SimplePipelines pipeline for a single gene that:
1. Extracts the reference sequence (samtools faidx)
2. Indexes the reference (bwa index)
3. Aligns queries to reference (bwa mem)
4. Extracts dbSNP variants for the region (bcftools view)

Each step declares file inputs/outputs for make-like freshness checking.
"""
function build_gene_pipeline(gene::AbstractString, chromosome::AbstractString,
                             start_coord::Int, stop_coord::Int,
                             fasta_path::AbstractString, vcf_path::AbstractString,
                             chromosome_name::AbstractString)
    ref_file = run_path("$(gene)_reference.fa")
    query_file = run_path("$(gene)_query.fa")
    sam_file = run_path("$(gene)_alignment.sam")
    vcf_file = run_path("$(gene)_dbSNP.vcf")
    region = "$(chromosome_name):$(start_coord)-$(stop_coord)"

    extract_ref = @step extract_ref([] => [ref_file]) =
        sh("samtools faidx $(fasta_path) $(region) > $(ref_file)")

    index_ref = @step index_ref([ref_file] => [ref_file * ".bwt"]) =
        sh("bwa index $(ref_file)")

    align_queries = @step align_queries([ref_file, query_file] => [sam_file]) =
        sh("bwa mem $(ref_file) $(query_file) > $(sam_file)")

    extract_variants = @step extract_variants([] => [vcf_file]) =
        sh("bcftools view -r $(region) $(vcf_path) > $(vcf_file)")

    pipeline = (extract_ref >> index_ref >> align_queries) & extract_variants
    Pipeline(pipeline, name="Gene: $gene")
end

"""
    process_gene_group(group, key, assembly_config, gene_start_coords,
                       threshold; run_dir="run") -> DataFrame

Process a single gene group through the full pipeline:
1. Resolve assembly files and chromosome names
2. Write query FASTA
3. Run shell pipeline (extract ref, index, align, extract variants)
4. Realign sequences
5. Score region against VCF variants
6. Return scored DataFrame

This is the main entry point called per gene group.
"""
function process_gene_group(group, key, assembly_config, gene_start_coords,
                            threshold::Float64; run_dir::AbstractString="run",
                            dataset_thresholds::AbstractDict{<:AbstractString,<:Real}=Dict{String,Float64}(),
                            threshold_policy::ThresholdPolicy=build_threshold_policy(threshold, dataset_thresholds),
                            significance_mode::Symbol=:threshold,
                            dataset_weights::AbstractDict{<:AbstractString,<:Real}=Dict{String,Float64}())
    RUN_DIR[] = run_dir
    mkpath(run_dir)

    vcf_path, fasta_path, chromosome_names = assembly_config["$(key.assembly)"]
    chromosome_name = chromosome_names[key.chromosome]

    gene = key.gene
    query_file = run_path("$(gene)_query.fa")
    ref_file = run_path("$(gene)_reference.fa")
    sam_file = run_path("$(gene)_alignment.sam")
    vcf_file = run_path("$(gene)_dbSNP.vcf")
    variants_tsv = run_path("$(gene)_variants.tsv")

    # Write query sequences
    write_query_fasta(query_file, group)

    # Build and run shell pipeline
    @info "Processing gene $(gene) at $(key.chromosome):$(key.start_coord)-$(key.stop_coord)"
    pipeline = build_gene_pipeline(gene, key.chromosome,
                                   key.start_coord, key.stop_coord,
                                   fasta_path, vcf_path, chromosome_name)
    run(pipeline, verbose=true, force=true)

    # Realign and score
    aln_names, aln_query, aln_ref, aln_pos = realign_to_reference(query_file, ref_file)
    sam_records = read_alignment_file(sam_file)
    vcf_records = read_variants_file(vcf_file)

    scored = score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref,
                          gene_start_coords, threshold=threshold,
                          dataset_thresholds=dataset_thresholds,
                          threshold_policy=threshold_policy,
                          significance_mode=significance_mode,
                          dataset_weights=dataset_weights)

    CSV.write(variants_tsv, scored, delim='\t')
    scored
end
