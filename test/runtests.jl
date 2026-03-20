using IgSNPer
using Test
using DataFrames
using XAM
using VariantCallFormat
using BioSequences
using Random
using SimplePipelines: @step, sh, Pipeline

const RUN_DIR = "run"
mkpath(RUN_DIR)

@testset "IgSNPer.jl" begin

    # =========================================================================
    # Types
    # =========================================================================
    @testset "VariantRecord" begin
        vr = VariantRecord("rs123", "A", ["T"], Dict("AF" => "0.5"), 100)
        @test vr.rsid == "rs123"
        @test vr.ref == "A"
        @test vr.alt == ["T"]
        @test vr.info == Dict("AF" => "0.5")
        @test vr.pos == 100
    end

    @testset "extract_coordinates" begin
        # Single string
        @test extract_coordinates("chr1:100-200") == ("chr1", 100, 200)
        @test extract_coordinates("chrX:1000-2000") == ("chrX", 1000, 2000)
        @test extract_coordinates("chrY:10000-20000") == ("chrY", 10000, 20000)
        # Extra dashes in format (only first match)
        @test extract_coordinates("chr1:100-200-300") == ("chr1", 100, 200)
        # Invalid format
        @test extract_coordinates("invalid") === nothing
        # Vector
        chrs, starts, stops = extract_coordinates(["chr1:100-200", "chr1:100-300"])
        @test chrs == ["chr1", "chr1"]
        @test starts == [100, 100]
        @test stops == [200, 300]
    end

    @testset "query_to_df" begin
        df = query_to_df(["A*01", "B*02"], ["ACGT", "TGCA"])
        @test size(df) == (2, 3)
        @test df[1, :allele] == "A*01"
        @test df[1, :sequence] == "ACGT"
        @test df[1, :gene] == "A"
        @test df[2, :allele] == "B*02"
        @test df[2, :gene] == "B"
    end

    @testset "join_and_report_missing" begin
        query = [("A*01", "ACGT"), ("B*02", "TGCA")]
        coords = DataFrame(
            coordinates=["chr1:100-200", "chr1:100-300"],
            gene=["A", "B"],
            assembly=[37, 38]
        )
        df = join_and_report_missing(coords, query)
        @test size(df) == (2, 5)
        @test "A" in df.gene
        @test "B" in df.gene
    end

    @testset "join_and_report_missing with missing genes" begin
        query = [("A*01", "ACGT"), ("C*03", "GGGG")]
        coords = DataFrame(
            coordinates=["chr1:100-200"],
            gene=["A"],
            assembly=[37]
        )
        df = join_and_report_missing(coords, query)
        # C*03 has gene "C" not in coordinates → should appear with missing coordinates
        not_found = filter(row -> ismissing(row.coordinates), df)
        @test nrow(not_found) == 1
    end

    # =========================================================================
    # FileIO
    # =========================================================================
    @testset "read_sequence_file" begin
        records = read_sequence_file("data/test.fa")
        @test length(records) == 2
        @test records[1][1] == "A*01"
        @test records[2][1] == "B*02"
        @test records[1][2] == "TCGTTTAGCGGAGCGGAAAAA"
        @test records[2][2] == "CTGAACGGATCTGATGGGTGTCCCT"
    end

    @testset "read_coordinates_file" begin
        df = read_coordinates_file("data/test.tsv")
        @test size(df) == (2, 3)
        @test df[1, :A] == 1
        @test df[2, :C] == 6
    end

    @testset "read_sequence_file missing file" begin
        @test_throws ArgumentError read_sequence_file("nonexistent.fa")
    end

    @testset "read_alignment_file" begin
        records = read_alignment_file("data/test.sam")
        @test length(records) == 2
        @test SAM.tempname(records[1]) == "A*01"
    end

    @testset "read_variants_file" begin
        records = read_variants_file("data/test.vcf")
        @test length(records) == 1
        @test VCF.pos(records[1]) == 167
    end

    @testset "load_config" begin
        config = load_config("../mapping.json")
        @test haskey(config, "37")
        @test haskey(config, "38")
        @test length(config["37"]) == 3
    end

    # =========================================================================
    # SequenceOps
    # =========================================================================
    @testset "mutate_sequence" begin
        Random.seed!(42)
        original = "ACGTACGT"
        mutated = mutate_sequence(original, 3)
        diffs = sum(a != b for (a, b) in zip(mutated, original))
        @test diffs == 3

        mutated1 = mutate_sequence(original, 1)
        diffs1 = sum(a != b for (a, b) in zip(mutated1, original))
        @test diffs1 == 1

        # Edge cases
        @test mutate_sequence("ACGT", 0) == "ACGT"
        @test_throws ArgumentError mutate_sequence("ACGT", -1)
        @test_throws ArgumentError mutate_sequence("ACGT", 5)
    end

    @testset "cigar_like" begin
        @test cigar_like("ATGCATGC", "ATGGATAC") == "2C_5G"
        # Equal sequences → empty
        @test cigar_like("AAAA", "AAAA") == ""
        # Length mismatch
        @test_throws ArgumentError cigar_like("AAA", "AAAA")
    end

    @testset "exclude_ranges" begin
        @test exclude_ranges("ABCDEFGHIJK", [4:6, 1:1]) == "BCGHIJK"
        @test exclude_ranges("ABCDEFGHIJK", [11:11]) == "ABCDEFGHIJ"
        @test exclude_ranges("ABCDEFGHIJK", [1:11]) == ""
        @test exclude_ranges("ABCDEFGHIJK", [1:100]) == ""
        # No ranges
        @test exclude_ranges("ABCDEF", UnitRange{Int64}[]) == "ABCDEF"
        # Adjacent ranges
        @test exclude_ranges("ABCDEF", [2:3, 4:5]) == "AF"
    end

    @testset "ins2nt" begin
        # Simple insertion in reference
        nts, q, r = ins2nt("ACGT", "AC-T")
        @test length(nts) == 1
        @test nts[1] == (3, "G")
        @test !contains(r, '-')
    end

    @testset "extract_variations" begin
        # Pure SNPs (no gaps)
        vars = IgSNPer.extract_variations("ACGT", "ACAT", 4)
        @test length(vars) == 1
        @test vars[1] == (3, "G")

        # No differences
        vars_none = IgSNPer.extract_variations("ACGT", "ACGT", 4)
        @test isempty(vars_none)
    end

    @testset "extract_snps!" begin
        variations = Tuple{Int,String}[]
        IgSNPer.extract_snps!(variations, "ACGT", "ACAT")
        @test length(variations) == 1
        @test variations[1] == (3, "G")

        # Length mismatch
        bad = Tuple{Int,String}[]
        @test_throws ArgumentError IgSNPer.extract_snps!(bad, "ACG", "ACAT")
    end

    # =========================================================================
    # FrequencyAnalysis
    # =========================================================================
    @testset "extract_groups_and_subgroups" begin
        freq_str = "1000Genomes:0.5,0.3,0.2|TOPMED:0.99,0.001,0.0"
        groups = extract_groups_and_subgroups(freq_str)
        @test haskey(groups, "1000Genomes")
        @test haskey(groups, "TOPMED")
        @test groups["1000Genomes"] ≈ [0.5, 0.3, 0.2]
        @test groups["TOPMED"] ≈ [0.99, 0.001, 0.0]
    end

    @testset "extract_groups_and_subgroups with missing values" begin
        freq_str = "ExAC:0.1,.,0.2"
        groups = extract_groups_and_subgroups(freq_str)
        @test groups["ExAC"] ≈ [0.1, 0.0, 0.2]
    end

    @testset "has_common" begin
        freqs_low = [0.0, 0.0, 0.0]
        freqs_high = [0.99, 0.001, 0.0]
        @test has_common(freqs_low, "A", ["T", "G"], "T", threshold=0.001) == false
        @test has_common(freqs_high, "A", ["T", "G"], "T", threshold=0.001) == true
        @test has_common(freqs_high, "A", ["T", "G"], "T", threshold=0.0011) == false
        @test has_common(freqs_high, "A", ["T", "G"], "T", threshold=0.00099) == true
        # Ref allele match
        @test has_common(freqs_high, "A", ["T", "G"], "A", threshold=0.5) == true
    end

    @testset "adjust_threshold" begin
        @test adjust_threshold(0.0001, "-") == 1.0001
        @test adjust_threshold(0.0001, "COMMON") == 0.0
        @test adjust_threshold(0.0001, "Assembly") == 0.0
        @test adjust_threshold(0.0001, "TOPMED") == 0.0001
        @test adjust_threshold(0.0001, "ExAC") == 0.0001
        @test adjust_threshold(0.0001, "TOPMED", dataset_thresholds=Dict("TOPMED" => 0.01)) == 0.01
    end

    # =========================================================================
    # VariantProcessing
    # =========================================================================
    @testset "create_records" begin
        vcf_records = read_variants_file("data/test.vcf")
        records = create_records(vcf_records)
        @test length(records) == 1
        @test records[1].pos == 167
    end

    @testset "extract_sam_info" begin
        sam_records = read_alignment_file("data/test.sam")
        seqs, positions, names = extract_sam_info(sam_records)
        @test length(seqs) == 2
        @test length(positions) == 2
        @test length(names) == 2
        @test names[1] == "A*01"
    end

    @testset "make_variant_row" begin
        row = IgSNPer.make_variant_row("A*01", "rs123", "156", "TOPMED",
            5, 1005, "T", "A", ["T", "G"], [0.99, 0.01],
            "ACGT", "ACAT")
        @test row.allele_name == "A*01"
        @test row.rsid == "rs123"
        @test row.aln_pos == 5
        @test row.genome_pos == 1005
    end

    @testset "score_region" begin
        sam_records = read_alignment_file("data/test.sam")
        vcf_records = read_variants_file("data/test.vcf")
        aln_pos = [[(1, "T"), (2, "G")], []]
        aln_query = ["T", "G", "G", "T", "A"]
        aln_ref = ["A", "C", "G", "T", "A"]
        starts = Dict("A" => 1, "B" => 1)

        scored = score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, starts)
        @test size(scored, 1) == 3  # 2 variants + 1 empty alignment
        @test size(scored, 2) == 12
        @test "allele_name" in names(scored)
        @test "rsid" in names(scored)
        @test "evidence" in names(scored)
    end

    @testset "classify_variants" begin
        # Build a minimal variants DataFrame
        variants = DataFrame(
            allele_name = ["A*01", "A*01", "B*02"],
            rsid = ["rs100", "rsUNK", "rs200"],
            dbSNP = ["156", "-", "156"],
            evidence = ["TOPMED", "-", "ExAC"],
            aln_pos = [5, 10, 3],
            genome_pos = [105, 110, 203],
            query_variant = ["T", "G", "C"],
            vcf_ref = ["A", "-", "G"],
            vcf_alt = [["T"], String[], ["C", "A"]],
            freq = [[0.99, 0.01], [0.0], [0.5, 0.3, 0.2]],
            aln_query = ["ACGT", "ACGT", "CCCC"],
            aln_ref = ["ACAT", "ACGT", "GCCC"],
        )
        result = classify_variants(variants, threshold=0.0001)
        @test size(result, 1) == 2  # A*01 and B*02
        @test "uncommon" in names(result)
        @test "common" in names(result)
        @test "uncommon_str" in names(result)
        @test "common_str" in names(result)
    end

    @testset "weighted significance mode" begin
        vcf_records = read_variants_file("data/test.vcf")
        sam_records = read_alignment_file("data/test.sam")
        aln_pos = [[(1, "T"), (2, "G")], []]
        aln_query = ["T", "G", "G", "T", "A"]
        aln_ref = ["A", "C", "G", "T", "A"]
        starts = Dict("A" => 1, "B" => 1)
        scored = score_region(
            sam_records, vcf_records, aln_pos, aln_query, aln_ref, starts;
            threshold=0.0001,
            significance_mode=:weighted,
            dataset_weights=Dict("TOPMED" => 10.0),
        )
        @test "evidence" in names(scored)
    end

    # =========================================================================
    # Pipeline helpers
    # =========================================================================
    @testset "write_query_fasta" begin
        group = DataFrame(allele=["X*01", "Y*02"], sequence=["AAAA", "CCCC"])
        path = joinpath(RUN_DIR, "test_write_query.fa")
        IgSNPer.write_query_fasta(path, group)
        @test isfile(path)
        content = read(path, String)
        @test contains(content, ">X*01")
        @test contains(content, "AAAA")
        @test contains(content, ">Y*02")
        @test contains(content, "CCCC")
        rm(path)
    end

    @testset "run_path" begin
        IgSNPer.RUN_DIR[] = "run"
        @test IgSNPer.run_path("test.fa") == joinpath("run", "test.fa")
    end

    # =========================================================================
    # Integration: generate_mutants
    # =========================================================================
    @testset "generate_mutants" begin
        Random.seed!(42)
        query = [("IGHV1-2*01", "ACGTACGT"), ("IGHV1-2*02", "TTTTAAAA")]
        mutants = IgSNPer.generate_mutants(query, 2)
        @test length(mutants) == 2
        # Each mutant name should contain _MUT_ suffix
        @test all(contains(m[1], "_MUT_") for m in mutants)
        # Each mutant should differ by exactly 2 positions
        for (i, (_, seq)) in enumerate(mutants)
            original_seq = query[i][2]
            diffs = sum(a != b for (a, b) in zip(seq, original_seq))
            @test diffs == 2
        end
    end

    @testset "generate_mutants zero mutations" begin
        query = [("A*01", "ACGT")]
        @test isempty(IgSNPer.generate_mutants(query, 0))
    end

    # =========================================================================
    # Integration: prepare_coordinates
    # =========================================================================
    @testset "prepare_coordinates" begin
        coords = DataFrame(
            gene = ["IGHV1-2", "IGHV3-11"],
            coordinates = ["14:106452669-106452964", "14:106573231-106573526"],
            assembly = [37, 37]
        )
        updated, gene_starts = IgSNPer.prepare_coordinates(coords)
        @test hasproperty(updated, :chromosome)
        @test hasproperty(updated, :start_coord)
        @test hasproperty(updated, :stop_coord)
        @test updated[1, :chromosome] == "14"
        @test gene_starts["IGHV1-2"] == 106452669
        @test gene_starts["IGHV3-11"] == 106573231
    end

    @testset "allele-specific gene remapping" begin
        query = [
            ("IGHV4-4*07_S4337", "ACGT"),
            ("IGHV4-4*02_S8360", "TGCA"),
            ("IGHV1-2*01", "GGGG"),
        ]
        allele_aliases = Dict(
            "IGHV4-4*07" => "IGHV4-4A",
            "IGHV4-4*02" => "IGHV4-4B",
        )
        remapped = IgSNPer.remap_query_alleles(query, allele_aliases)
        @test remapped[1][1] == "IGHV4-4A*07_S4337"
        @test remapped[2][1] == "IGHV4-4B*02_S8360"
        @test remapped[3][1] == "IGHV1-2*01"
    end

    # =========================================================================
    # Shell tool integration (requires samtools, bwa, bcftools)
    # =========================================================================
    has_tools = all(!isnothing, [Sys.which("samtools"), Sys.which("bwa"), Sys.which("bcftools")])

    if has_tools
        @testset "check_tools" begin
            @test check_tools() === nothing  # Should not throw
        end

        @testset "execute_call equivalents" begin
            # Test that basic shell commands work through SimplePipelines
            using SimplePipelines
            result = run(Pipeline(Step(:ls, `ls`), name="ls"), verbose=false, force=true)
            @test length(result) == 1
            @test result[1].success
        end

        @testset "shell pipeline integration" begin
            # Compress and index test data like the original tests did
            using SimplePipelines
            setup = @step setup_bgzip = sh("bgzip -kf data/GCF_000001405.25")
            result = run(Pipeline(setup, name="bgzip"), verbose=false, force=true)
            @test result[end].success

            setup2 = @step setup_bgzip_fna = sh("bgzip -kf data/GCF_000001405.25_GRCh37.p13_genomic.fna")
            result2 = run(Pipeline(setup2, name="bgzip_fna"), verbose=false, force=true)
            @test result2[end].success

            setup3 = @step setup_bwa_index = sh("bwa index data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz")
            result3 = run(Pipeline(setup3, name="bwa_index"), verbose=false, force=true)
            @test result3[end].success

            setup4 = @step setup_bcftools_index = sh("bcftools index data/GCF_000001405.25.gz -f")
            result4 = run(Pipeline(setup4, name="bcftools_index"), verbose=false, force=true)
            @test result4[end].success
        end

        @testset "vcf_region via process_gene_group" begin
            config = load_config("../mapping.json")
            group = DataFrame(
                allele=["A*01", "A*01"],
                sequence=["ACGT", "ACGT"],
                gene=["A", "A"],
                assembly=[37, 38]
            )
            key = (assembly=37, chromosome="1", start_coord=100, stop_coord=200, gene="A")
            gene_starts = Dict("A" => 100)
            scored = process_gene_group(group, key, config, gene_starts, 0.0001, run_dir=RUN_DIR)
            @test scored isa DataFrame
        end

        @testset "realign_to_reference" begin
            # This depends on the vcf_region test having created the files
            query_name = "run/A_query.fa"
            reference_name = "run/A_reference.fa"
            if isfile(query_name) && isfile(reference_name)
                result = realign_to_reference(query_name, reference_name)
                @test length(result) == 4
            end
        end
    else
        @info "Skipping shell tool tests (samtools/bwa/bcftools not found)"
    end

    # =========================================================================
    # Groupby structure test (pure Julia, no tools needed)
    # =========================================================================
    @testset "DataFrame groupby structure" begin
        df = DataFrame(
            assembly=[37, 38],
            chromosome=["1", "1"],
            start_coord=[100, 200],
            stop_coord=[200, 300],
            gene=["A", "B"]
        )
        grouped = groupby(df, [:assembly, :chromosome, :start_coord, :stop_coord, :gene])
        @test length(grouped) == 2
        for key in keys(grouped)
            @test size(grouped[key]) == (1, 5)
        end
    end
end
