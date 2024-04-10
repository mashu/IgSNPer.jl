using IgSNPer
using Test
using DataFrames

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
        records = read_fasta("data/test.fa")
        @test length(records) == 2
        @test records[1][1] == "A*01"
        @test records[2][1] == "B*02"
        @test records[1][2] == "TCGTTTAGCGGAGCGGAAAAA"
        @test records[2][2] == "CTGAACGGATCTGATGGGTGTCCCT"
    end

    @testset "read_tsv" begin
        df = read_tsv("data/test.tsv")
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
        @test execute_call("bgzip -k data/GCF_000001405.25") == true
        @test execute_call("bgzip -k data/GCF_000001405.25_GRCh37.p13_genomic.fna") == true
        @test execute_call("bwa index data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz") == true
    end

    @testset "vcf_region" begin
        group = DataFrame(allele=["A*01", "A*01"], sequence=["ACGT", "ACGT"], gene=["A", "A"], assembly=[37, 38])
        key = (assembly=37, chromosome="1", start_coord=100, stop_coord=200, gene="A")
        vcf_name, sam_name = vcf_region(group, key)
        @test isfile(vcf_name)
        @test isfile(sam_name)
    end
    
    @testset "realign_to_reference" begin
        query_name = "A_query.fa"
        reference_name = "A_reference.fa"
        aligned_sequence = realign_to_reference(query_name, reference_name)
        @test length(aligned_sequence) == 2
    end
end
