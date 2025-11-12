using CSV
using DataFrames
using FASTX
include("KeyedSets.jl")
using .KeyedSets: KeyedSet

function read_fasta(filepath::String)
    records = Vector{Tuple{String, String}}()
    for record in open(FASTA.Reader, filepath)
        push!(records, (FASTA.description(record), FASTA.sequence(record)))
    end
    return records
end
function write_fasta(filepath::String, records::Vector{Tuple{String, String}})
    open(filepath, "w") do io
        for (name, sequence) in records
            println(io, ">$name")
            println(io, sequence)
        end
    end
end
function write_sequence(filepath::String, sequences::Vector{String})
    open(filepath, "w") do io
        for name in sequences
            println(io, name)
        end
    end
end

# Data file paths
const IMGT_FASTA_PATH = "dbdata/IMGT/IGHV.fasta"
const KIHDB_FASTA_PATH = "dbdata/KIHDB/FEB_12_IGHV.fasta"
const OGRDB_FASTA_PATH = "dbdata/OGRDB/Homo_sapiens_IGH_VDJ_rev_9_ungapped_ex.fasta"

# Load raw FASTA
imgt_raw = read_fasta(IMGT_FASTA_PATH)
@assert length(imgt_raw) > 1 "Missing IMGT data - no sequences found in file: $IMGT_FASTA_PATH"
kihdb_raw = read_fasta(KIHDB_FASTA_PATH)
@assert length(kihdb_raw) > 1 "Missing KIHDB data - no sequences found in file: $KIHDB_FASTA_PATH"
ogrdb_raw = filter(x->startswith(x[1],"IGHV"), read_fasta(OGRDB_FASTA_PATH))
@assert length(ogrdb_raw) > 1 "Missing OGRDB data - no sequences found in file: $OGRDB_FASTA_PATH"

# Ban some genes we don't compare
ban_list = ["IGHV4-38-2", "IGHV3-30-5","IGHV3-62","IGHV3-NL1*01"]
filter!(x->!(split(x[1],"*")[1] in ban_list), kihdb_raw)

# Create reference gene set from KIHDB of genes used for comparision, such that same genes are used in both databases
gene_set = Set(first.(split.(first.(kihdb_raw),'*')))
push!(gene_set, "IGHV4-4") # To be renamed later

imgt_germline = filter(imgt_raw) do (desc, seq)
    name = split(desc, '|')[2]
    gene = split(name, '*')[1]
    if gene in gene_set
        return true
    end
    return false
end
imgt_germline = map(imgt_germline) do (desc, seq)
    name = split(desc, '|')[2]
    seq = uppercase(replace(seq, '.' => ""))
    (String(name), String(seq))
end

# Remap some alleles
imgt_germline = replace.(imgt_germline, "IGHV4-30-4*09" => "IGHV4-31*03")
imgt_germline = replace.(imgt_germline, "IGHV4-30-2*07" => "IGHV4-30-4*01")

# IGHV4-4 is renamed to IGHV4-4A and IGHV4-4B because of distinct genomic locations for these alleles
imgt_germline = replace.(imgt_germline, "IGHV4-4*01" => "IGHV4-4B*01")
imgt_germline = replace.(imgt_germline, "IGHV4-4*02" => "IGHV4-4B*02")
imgt_germline = replace.(imgt_germline, "IGHV4-4*03" => "IGHV4-4B*03")
imgt_germline = replace.(imgt_germline, "IGHV4-4*04" => "IGHV4-4B*04")
imgt_germline = replace.(imgt_germline, "IGHV4-4*05" => "IGHV4-4B*05")
imgt_germline = replace.(imgt_germline, "IGHV4-4*10" => "IGHV4-4B*10")
imgt_germline = replace.(imgt_germline, "IGHV4-4*06" => "IGHV4-4A*06")
imgt_germline = replace.(imgt_germline, "IGHV4-4*07" => "IGHV4-4A*07")
imgt_germline = replace.(imgt_germline, "IGHV4-4*12" => "IGHV4-4A*12")
imgt_germline = replace.(imgt_germline, "IGHV4-4*08" => "IGHV4-4A*08")
imgt_germline = replace.(imgt_germline, "IGHV4-4*09" => "IGHV4-4A*09")


# Also databases
filter!(x->!(split(x[1],"*")[1] in ban_list), imgt_germline)
filter!(x->!(split(x[1],"*")[1] in ban_list), ogrdb_raw)

ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*01" => "IGHV4-4B*01")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*02" => "IGHV4-4B*02")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*03" => "IGHV4-4B*03")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*04" => "IGHV4-4B*04")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*05" => "IGHV4-4B*05")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*10" => "IGHV4-4B*10")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*06" => "IGHV4-4A*06")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*07" => "IGHV4-4A*07")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*08" => "IGHV4-4A*08")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*09" => "IGHV4-4A*09")
ogrdb_raw = replace.(ogrdb_raw, "IGHV4-4*12" => "IGHV4-4A*12")

kihdb_raw = replace.(kihdb_raw, "IGHV4-4*01" => "IGHV4-4B*01")
kihdb_raw = replace.(kihdb_raw, "IGHV4-4*02" => "IGHV4-4B*02")
kihdb_raw = replace.(kihdb_raw, "IGHV4-4*03" => "IGHV4-4B*03")
kihdb_raw = replace.(kihdb_raw, "IGHV4-4*07" => "IGHV4-4B*07")
kihdb_raw = replace.(kihdb_raw, "IGHV4-4*08" => "IGHV4-4B*08")
kihdb_raw = replace.(kihdb_raw, "IGHV4-4*09" => "IGHV4-4B*09")

# Create KeyedSets
@info "Creating IMGT KeyedSet"
ks_imgt = KeyedSet(reverse.(imgt_germline))

@info "Creating KIHDB KeyedSet"
ks_kihdb = KeyedSet(reverse.(kihdb_raw))

# Get Venn sets
@info "IMGT: $(length(ks_imgt)), KIHDB: $(length(ks_kihdb))"

# Get Venn sets
imgt_only_kihdb_only = setdiff(ks_imgt, ks_kihdb)
imgt_only_kihdb_only_names = sort(last.(collect(imgt_only_kihdb_only)))
kihdb_only_imgt_only = setdiff(ks_kihdb, ks_imgt)
kihdb_only_imgt_only_names = sort(last.(collect(kihdb_only_imgt_only)))
imgt_kidh_common = intersect(ks_imgt, ks_kihdb)
imgt_kidh_common_names = sort(last.(collect(imgt_kidh_common)))

# Write files with sequences one sequence per line in txt file without idenfifiers
imgt_txt = first.(collect(ks_imgt))
kihdb_txt = first.(collect(ks_kihdb))
write_sequence("IMGTseq_V.txt", imgt_txt)
write_sequence("KIHDBseq_V.txt", kihdb_txt)

# Write files with sequence in fasta
write_fasta("IMGTseq_V.fasta", sort(imgt_germline, by=first))
write_fasta("KIHDBseq_V.fasta", sort(kihdb_raw, by=first))
write_fasta("OGRDBseq_V.fasta", sort(ogrdb_raw, by=first))

# Run SNPer
include("../src/IgSNPer.jl")
using .IgSNPer
IgSNPer.real_main(["IMGTseq_V.fasta","data/coordinates.tsv", "IMGT_V_snper-07-Feb-2025.tsv" ,"-n","0","--json","../mapping.json"])
IgSNPer.real_main(["KIHDBseq_V.fasta","data/coordinates.tsv", "KIHDB_V_snper-07-Feb-2025.tsv" ,"-n","0","--json","../mapping.json"])
IgSNPer.real_main(["OGRDBseq_V.fasta","data/coordinates.tsv", "OGRDB_V_snper-07-Feb-2025.tsv" ,"-n","0","--json","../mapping.json"])

# Combine results for plotting frequency
imgt_common = CSV.read("IMGT_V_snper-07-Feb-2025.tsv", DataFrame, delim='\t')
kihdb_common = CSV.read("KIHDB_V_snper-07-Feb-2025.tsv", DataFrame, delim='\t')
ogrdb_common = CSV.read("OGRDB_V_snper-07-Feb-2025.tsv", DataFrame, delim='\t')

imgt_common[:,:database] .= "IMGT"
kihdb_common[:,:database] .= "KIAVRA"
ogrdb_common[:,:database] .= "AIRR-C"

imgt_exclusive = filter(x->x.allele_name in imgt_only_kihdb_only_names, imgt_common)
imgt_exclusive[:,:database] .= "IMGT_only"
kihdb_exclusive = filter(x->x.allele_name in kihdb_only_imgt_only_names, kihdb_common)
kihdb_exclusive[:,:database] .= "KIHDB_only"
imgt_intersection = filter(x->x.allele_name in imgt_kidh_common_names, imgt_common)
imgt_intersection[:,:database] .= "IMGT_KIHDB"

common = vcat(imgt_exclusive, kihdb_exclusive, imgt_intersection)
common_combined = combine(groupby(common, [:database, :uncommon]), nrow => :count)
df_freq = combine(groupby(common_combined, :database)) do group
    total = sum(group.count)
    transform(group, :count => (c -> c / total) => :frequency)
end
df_freq[df_freq.uncommon .>= 10,:uncommon] .= 10
df_freq[:,:score] .= map(x->x >= 10 ? "10+" : "$x", df_freq.uncommon)

# Write stacked bar data for plotting in R
open("common_freq-07-Feb-2025.tsv", "w") do io
    println(io, "database\tuncommon\tcount\tfrequency\tscore")
    for row in eachrow(df_freq)
        println(io, join(row, "\t"))
    end
end

# Combine results for plotting frequency with OGRDB set
common_all = vcat(imgt_common, kihdb_common, ogrdb_common)
common_all = combine(groupby(common_all, [:database, :uncommon]), nrow => :count)
df_freq = combine(groupby(common_all, :database)) do group
    total = sum(group.count)
    transform(group, :count => (c -> c / total) => :frequency)
end
df_freq[df_freq.uncommon .>= 10,:uncommon] .= 10
df_freq[:,:score] .= map(x->x >= 10 ? "10+" : "$x", df_freq.uncommon)

# Write stacked bar data for plotting in R
open("common_freq-all-07-Feb-2025.tsv", "w") do io
    println(io, "database\tuncommon\tcount\tfrequency\tscore")
    for row in eachrow(df_freq)
        println(io, join(row, "\t"))
    end
end
