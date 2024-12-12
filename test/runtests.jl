using IgSNPer
using Test
using DataFrames
using XAM
using VariantCallFormat
using IgSNPer.FileIO: read_sequence_file, read_coordinates_file, load_config, read_variants_file, read_alignment_file
using IgSNPer.SystemOps: execute_call, vcf_region
using IgSNPer.SequenceOps: exclude_ranges, ins2nt, mutate_sequence, cigar_like, realign_to_reference
using IgSNPer.Types: VariantRecord, extract_coordinates, query_to_df
using IgSNPer.VariantRecords: create_records
using IgSNPer.FrequencyAnalysis: has_common
using IgSNPer.VariantClassification: score_region, remove_common_keys!

const RUN_DIR = "run"
mkpath(RUN_DIR)

@testset "IgSNPer.jl" begin
    @testset "VariantRecord" begin
        variant = VariantRecord("rs123", "A", ["T"], Dict("AF" => "0.5"), 100)
        @test variant.rsid == "rs123"
        @test variant.ref == "A"
        @test variant.alt == ["T"]
        @test variant.info == Dict("AF" => "0.5")
        @test variant.pos == 100
    end

    @testset "read_fasta" begin
        records = read_sequence_file("data/test.fa")
        @test length(records) == 2
        @test records[1][1] == "A*01"
        @test records[2][1] == "B*02"
        @test records[1][2] == "TCGTTTAGCGGAGCGGAAAAA"
        @test records[2][2] == "CTGAACGGATCTGATGGGTGTCCCT"
    end

    @testset "read_tsv" begin
        df = read_coordinates_file("data/test.tsv")
        @test size(df) == (2, 3)
        @test df[1, :A] == 1
        @test df[1, :B] == 2
        @test df[1, :C] == 3
        @test df[2, :A] == 4
        @test df[2, :B] == 5
        @test df[2, :C] == 6
    end

    @testset "extract_coordinates" begin
        @test extract_coordinates("chr1:100-200") == ("chr1", 100, 200)
        @test extract_coordinates("chrX:1000-2000") == ("chrX", 1000, 2000)
        @test extract_coordinates("chrY:10000-20000") == ("chrY", 10000, 20000)
        @test extract_coordinates("chr1:100-200-300") == ("chr1", 100, 200)
        @test extract_coordinates(["chr1:100-200","chr1:100-300"]) == (["chr1", "chr1"], [100, 100], [200, 300])
    end

    @testset "query_to_df" begin
        alleles = ["A*01", "B*02"]
        sequences = ["ACGT", "TGCA"]
        df = query_to_df(alleles, sequences)
        @test size(df) == (2, 3)
        @test df[1, :allele] == "A*01"
        @test df[1, :sequence] == "ACGT"
        @test df[1, :gene] == "A"
        @test df[2, :allele] == "B*02"
        @test df[2, :sequence] == "TGCA"
        @test df[2, :gene] == "B"
    end

    @testset "join_and_report_missing" begin
        query = [("A*01", "ACGT"), ("B*02", "TGCA")]
        coordinates = DataFrame(coordinates=["chr1:100-200", "chr1:100-300"], gene=["A", "B"], assembly=[37, 38])
        df = join_and_report_missing(coordinates, query)
        @test size(df) == (2, 5)
    end

    @testset "execute_calls" begin
        @test execute_call("ls") == true
        @test execute_call("bgzip -kf data/GCF_000001405.25") == true
        @test execute_call("bgzip -kf data/GCF_000001405.25_GRCh37.p13_genomic.fna") == true
        @test execute_call("bwa index data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz") == true
        @test execute_call("bcftools index data/GCF_000001405.25.gz -f") == true
    end

    @testset "load_config" begin
        json_file = "../mapping.json"
        json_data = load_config(json_file)
        @test json_data["37"] !== nothing
        @test json_data["38"] !== nothing
    end

    @testset "vcf_region" begin
        json_file = "../mapping.json"
        json_data = load_config(json_file)
        group = DataFrame(allele=["A*01", "A*01"], sequence=["ACGT", "ACGT"], gene=["A", "A"], assembly=[37, 38])
        key = (assembly=37, chromosome="1", start_coord=100, stop_coord=200, gene="A")
        vcf_name, sam_name = vcf_region(group, key, json_data)
        @test isfile(vcf_name)
        @test isfile(sam_name)
    end

    @testset "realign_to_reference" begin
        query_name = "run/A_query.fa"
        reference_name = "run/A_reference.fa"
        aligned_sequence = realign_to_reference(query_name, reference_name)
        @test length(aligned_sequence) == 4
    end

    @testset "read_alignment_file" begin
        sam_records = read_alignment_file("data/test.sam")
        @test length(sam_records) == 2
        @test SAM.tempname(sam_records[1]) == "A*01"
        @test SAM.tempname(sam_records[2]) == "A*01"
    end

    @testset "read_variants_file" begin
        vcf_records = read_variants_file("data/test.vcf")
        @test length(vcf_records) == 1
        @test VCF.pos(vcf_records[1]) == 167
    end

    @testset "exclude_ranges" begin
        @test exclude_ranges("ABCDEFGHIJK", [(4:6), (1:1)]) == "BCGHIJK"
        @test exclude_ranges("ABCDEFGHIJK", [(11:11)]) == "ABCDEFGHIJ"
        @test exclude_ranges("ABCDEFGHIJK", [(1:11)]) == ""
        @test exclude_ranges("ABCDEFGHIJK", [(1:100)]) == ""
    end

    @testset "create_records" begin
        vcf_records = read_variants_file("data/test.vcf")
        records = create_records(vcf_records)
        @test length(records) == 1
        @test records[1].pos == 167
    end

    @testset "extract_sam_info" begin
        sam_records = read_alignment_file("data/test.sam")
        aligned_sequences, aligned_positions, aligned_names = extract_sam_info(sam_records)
        @test length(aligned_sequences) == 2
        @test length(aligned_positions) == 2
        @test length(aligned_names) == 2
    end

    @testset "extract_groups_and_subgroups" begin
        df = DataFrame(assembly=[37, 38], chromosome=["1", "1"], start_coord=[100, 200], stop_coord=[200, 300], gene=["A", "B"])
        grouped = groupby(df, [:assembly, :chromosome, :start_coord, :stop_coord, :gene])
        grouped_keys = keys(grouped)
        grouped_scores = []
        for i in eachindex(grouped_keys)
            key = grouped_keys[i]
            group = grouped[key]
            @test size(group) == (1, 5)
        end
    end

    @testset "has_common" begin
        groups = Dict("1000Genomes" => [0.0, 0.0, 0.0], "TOPMED" => [0.99, 0.001, 0.0])
        @test has_common(groups["1000Genomes"], "A", ["T","G"], "T", threshold=0.001) == false
        @test has_common(groups["TOPMED"], "A", ["T","G"], "T", threshold=0.001) == true
        @test has_common(groups["TOPMED"], "A", ["T","G"], "T", threshold=0.0011) == false
        @test has_common(groups["TOPMED"], "A", ["T","G"], "T", threshold=0.00099) == true
    end

    @testset "score_region" begin
        sam_name = "data/test.sam"
        vcf_name = "data/test.vcf"
        aln_pos = [[(1, "T"), (2, "G")], []]
        aln_query = ["T", "G", "G", "T", "A"]
        aln_ref = ["A", "C", "G", "T", "A"]
        start = Dict("A"=>1, "B"=>1)
        sam_records = read_alignment_file(sam_name)
        vcf_records = read_variants_file(vcf_name)
        scored = score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, start)
        @test size(scored) == (3, 12)
    end

    @testset "remove_common_keys!" begin
        groups = Dict("1"=>1, "2"=>2, "3"=>3)
        remove_common_keys!(groups, Dict("2"=>2))
        @test length(groups) == 2
    end

    @testset "mutate_sequence" begin
        @test sum([a!=b for (a,b) in zip(mutate_sequence("ACGTACGT", 3),"ACGTACGT")]) == 3
        @test sum([a!=b for (a,b) in zip(mutate_sequence("ACGTACGT", 1),"ACGTACGT")]) == 1
    end

    @testset "cigar_like" begin
        @test cigar_like("ATGCATGC","ATGGATAC") == "2C_5G"
    end
end
