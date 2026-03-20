@setup_workload begin
    coordinates = DataFrame(
        gene = ["IGHV1-2"],
        coordinates = ["14:106452669-106452964"],
        assembly = [37],
    )
    query = [("IGHV1-2*01", "ACGTACGT")]

    @compile_workload begin
        prepared_coordinates, _ = prepare_coordinates(coordinates)
        joined = join_and_report_missing(prepared_coordinates, query)
        grouped = groupby(joined, [:assembly, :chromosome, :start_coord, :stop_coord, :gene])
        isempty(grouped)
        mutate_sequence("ACGTACGT", 1)
        cigar_like("ATGC", "ATGT")
        extract_groups_and_subgroups("1000Genomes:0.9,0.1")
    end
end
