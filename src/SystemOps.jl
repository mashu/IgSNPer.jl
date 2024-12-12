module SystemOps
    export execute_call, vcf_region

    const RUN_DIR = "run"

    """
    Generate a file path inside the run directory
    """
    function run_path(filename::String)
        return joinpath(RUN_DIR, filename)
    end

    """
    Execute shell command safely
    """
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

    """
    Check required system tools are available
    """
    function check_tools()
        required_tools = ["samtools", "bwa", "bcftools"]
        for tool in required_tools
            if Sys.which(tool) === nothing
                error("$tool is not available on this system.")
            end
        end
    end

    """
    Process VCF region and create necessary files
    """
    function vcf_region(group, key, assembly_to_files)
        check_tools()

        vcf_path, fasta_path, chromosome_names = assembly_to_files["$(key.assembly)"]
        chromosome_name = chromosome_names[key.chromosome]
        reference_name = run_path("$(key.gene)_reference.fa")
        query_name = run_path("$(key.gene)_query.fa")
        sam_name = run_path("$(key.gene)_alignment.sam")

        # Extract reference sequence
        @info "Extracting reference sequence for $(key.gene) in region $(key.chromosome):$(key.start_coord)-$(key.stop_coord)"
        cmd = "samtools faidx $(fasta_path) $(chromosome_name):$(key.start_coord)-$(key.stop_coord) > $reference_name"
        execute_call(cmd)

        # Index reference
        cmd = "bwa index $reference_name"
        execute_call(cmd)

        # Write query sequences
        @info "Writing query sequences to $query_name"
        open(query_name, "w") do io
            for row in eachrow(group)
                write(io, ">", row.allele, "\n", row.sequence, "\n")
            end
        end

        # Align sequences
        cmd = "bwa mem $reference_name $query_name > $sam_name"
        execute_call(cmd)

        # Extract variants
        @info "Extracting possible variants for a gene $(key.gene) in region $(key.chromosome):$(key.start_coord)-$(key.stop_coord)"
        vcf_name = run_path("$(key.gene)_dbSNP.vcf")
        cmd = "bcftools view -r $(chromosome_name):$(key.start_coord)-$(key.stop_coord) $vcf_path > $vcf_name"
        execute_call(cmd)

        return vcf_name, sam_name
    end
end