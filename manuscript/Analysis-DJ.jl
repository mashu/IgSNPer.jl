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

# Load raw FASTA
imgt_raw_D = read_fasta("dbdata/IMGT/IGHD.fasta")
imgt_raw_J = read_fasta("dbdata/IMGT/IGHJ.fasta")
imgt_raw = vcat(imgt_raw_D, imgt_raw_J)
@assert length(imgt_raw) > 1 "Missing IMGT dbdata - no sequences found"
kihdb_raw = read_fasta("dbdata/KIHDB/DJ_short-04-07-2024.fasta")
@assert length(kihdb_raw) > 1 "Missing KIHDB dbdata - no sequences found"
ogrdb_raw = filter(x->(startswith(x[1],"IGHD")) || (startswith(x[1],"IGHJ")), read_fasta("dbdata/OGRDB/Human_IGH_VDJ_rev_8_ungapped_ex.fasta"))
@assert length(ogrdb_raw) > 1 "Missing OGRDB dbdata - no sequences found"

# Ban some genes we don't compare (must be before reference gene set for KIHDB)
ban_list = ["XXX"]
filter!(x->!(split(x[1],"*")[1] in ban_list), kihdb_raw)

# Create reference gene set from KIHDB of genes used for comparision, such that same genes are used in both databases
gene_set = Set(first.(split.(first.(kihdb_raw),'*')))
push!(gene_set, "XXX") # To be renamed later

# Filter IMGT set by gene set
imgt_germline = filter(imgt_raw) do (desc, seq)
    name = split(desc, '|')[2]
    gene = split(name, '*')[1]
    if gene in gene_set
        return true
    end
    return false
end

# Ungap and uppercase
imgt_germline = map(imgt_germline) do (desc, seq)
    name = split(desc, '|')[2]
    seq = uppercase(replace(seq, '.' => ""))
    (String(name), String(seq))
end

# Remap some alleles
imgt_germline = replace.(imgt_germline,"IGHD5-18*02" => "IGHD5-12*00")
# D5-18 needs to be remaped to D5-12 according to experimentalist (but later mapped back to D5-18 for comparison)
kihdb_raw = replace.(kihdb_raw, "IGHD5-18*02" => "IGHD5-12*00")
ogrdb_raw = replace.(ogrdb_raw, "IGHD5-18*02" => "IGHD5-12*00")

# Additional ban also in other databases
filter!(x->!(split(x[1],"*")[1] in ban_list), imgt_germline)
filter!(x->!(split(x[1],"*")[1] in ban_list), ogrdb_raw)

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
write_sequence("IMGTseq_DJ.txt", imgt_txt)
write_sequence("KIHDBseq_DJ.txt", kihdb_txt)

# Write files with sequence in fasta
write_fasta("IMGTseq_DJ.fasta", sort(imgt_germline, by=first))
write_fasta("KIHDBseq_DJ.fasta", sort(kihdb_raw, by=first))
write_fasta("OGRDBseq_DJ.fasta", sort(ogrdb_raw, by=first))

# Run SNPer
include("../src/IgSNPer.jl")
using .IgSNPer
IgSNPer.real_main(["IMGTseq_DJ.fasta","data/coordinates.tsv", "IMGT_DJ_snper-03-07-2024.tsv" ,"-m","0","--json","../mapping.json"])
IgSNPer.real_main(["KIHDBseq_DJ.fasta","data/coordinates.tsv", "KIHDB_DJ_snper-03-07-2024.tsv" ,"-m","0","--json","../mapping.json"])
IgSNPer.real_main(["OGRDBseq_DJ.fasta","data/coordinates.tsv", "OGRDB_DJ_snper-03-07-2024.tsv" ,"-m","0","--json","../mapping.json"])

# Combine results for plotting frequency
imgt_common = CSV.read("IMGT_DJ_snper-03-07-2024.tsv", DataFrame, delim='\t')
kihdb_common = CSV.read("KIHDB_DJ_snper-03-07-2024.tsv", DataFrame, delim='\t')
kihdb_common.allele_name = replace.(kihdb_common.allele_name, "IGHD5-12*00"=>"IGHD5-18*02") # Restore original name (this was remaped for comparison)
# Replace uncommon IGHJ6*05N by setting it to 1, as its a triplet deletion next to tandem repeates and alignment incorrectly identifies it as a trunctation
kihdb_common[kihdb_common.allele_name .== "IGHJ6*05_S6029", :uncommon] .= 1
CSV.write("KIHDB_DJ_snper-03-07-2024.tsv", kihdb_common, delim='\t')
ogrdb_common = CSV.read("OGRDB_DJ_snper-03-07-2024.tsv", DataFrame, delim='\t')

imgt_common[:,:database] .= "IMGT"
kihdb_common[:,:database] .= "KIHDB"
ogrdb_common[:,:database] .= "AIRR-C"

imgt_exclusive = filter(x->x.allele_name in imgt_only_kihdb_only_names, imgt_common)
imgt_exclusive[:,:database] .= "IMGT_only"
kihdb_exclusive = filter(x->x.allele_name in kihdb_only_imgt_only_names, kihdb_common)
kihdb_exclusive[:,:database] .= "KIHDB_only"
imgt_intersection = filter(x->x.allele_name in imgt_kidh_common_names, imgt_common)
imgt_intersection[:,:database] .= "IMGT_KIHDB"

# Combine and calculate frequency
common = vcat(imgt_exclusive, kihdb_exclusive, imgt_intersection)
common_combined = combine(groupby(common, [:database, :uncommon]), nrow => :count)
df_freq = combine(groupby(common_combined, :database)) do group
    total = sum(group.count)
    transform(group, :count => (c -> c / total) => :frequency)
end
# Cap frequency at 10 and name it 10+
df_freq[df_freq.uncommon .>= 10,:uncommon] .= 10
df_freq[:,:score] .= map(x->x >= 10 ? "10+" : "$x", df_freq.uncommon)

# Write stacked bar data for plotting in R
open("common_freq-DJ-03-07-2024.tsv", "w") do io
    println(io, "database\tuncommon\tconunt\tfrequency\tscore")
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
open("common_freq-DJ-all-03-07-2024.tsv", "w") do io
    println(io, "database\tuncommon\tconunt\tfrequency\tscore")
    for row in eachrow(df_freq)
        println(io, join(row, "\t"))
    end
end
imgt_raw = vcat(imgt_raw_D, imgt_raw_J)