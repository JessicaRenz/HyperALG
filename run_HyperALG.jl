const USAGE = """
Usage: julia --project=<path to HyperALG> run_HyperALG.jl <dataset.txt> [output_dir]

  <dataset.txt>  text file with one binary string per line (e.g. 0101)
  [output_dir]   directory for the result files (default: ./output in the current directory)
"""

#Check that the number of arguments is correct
if !(1 <= length(ARGS) <= 2) || ARGS[1] in ("-h", "--help")
	print(USAGE)
	exit(length(ARGS) >= 1 && ARGS[1] in ("-h", "--help") ? 0 : 1)
end

#Get command line arguments
input_path = abspath(ARGS[1])
output_dir = abspath(length(ARGS) >= 2 ? ARGS[2] : "output")

#Error if input file doesn't exist
if !isfile(input_path)
	println(stderr, "ERROR: Input file not found: $input_path")
	exit(1)
end

println("Loading HyperALG (the first start can take a while because Oscar.jl has to be loaded) ...")
include(joinpath(@__DIR__, "src", "HyperALG.jl"))

data_label = basename(input_path)

#Infer L from the first non-empty line of the file (surrounding whitespace is ignored)
first_line = ""
for line in eachline(input_path)
	if !isempty(strip(line))
		global first_line = strip(line)
		break
	end
end

if isempty(first_line)
	println(stderr, "ERROR: No data found in $data_label")
	exit(1)
end

L = length(first_line)
if L < 2
    	println(stderr, "ERROR: HyperALG needs at least L=2 features, but $data_label contains strings of length $L. For L = 1 there are no free transition parameters, so there is no polynomial system to set up.")
    	exit(1)
end

println("Creating polynomials for L= $L with data from $data_label")

#-----main function starts----

transitions = possible_transitions(L);
n_partners = transitions.n_partners;
cumulative_partners = transitions.cumulative_partners;
partners = transitions.partners;
edges_list = edges(L,n_partners,cumulative_partners,partners);
start = edges_list.start;
dest = edges_list.dest;

# Give the memory of no longer needed variables free
transitions = nothing
n_partners = nothing
cumulative_partners = nothing
partners = nothing
edges_list = nothing

varis = define_variables(L, start, dest);
a = varis.a;
b = varis.b;
N = read_data(L,input_path);
As = A_polynomials(L,varis.R,a,b,N,start,dest,varis.alist,varis.blist);

N = nothing

P = polynomial_system(L,varis.R,a,b,As,start,dest,varis.alist,varis.blist);

As = nothing

P_red = remove_variables(start,dest,L,a,varis.alist,b,varis.blist,P.P_list,P.Pb_list,P.index_list);

P = nothing
P_final = remove_polynomials(P_red,L)


mkpath(output_dir)
result_file = joinpath(output_dir, "polynomials_$data_label")
a_variables_file = joinpath(output_dir, "a_variables_$data_label")
b_variables_file = joinpath(output_dir, "b_variables_$data_label")



println("Writing polynomials in file $result_file and the variable - edges correspondences in $a_variables_file and $b_variables_file")

open(result_file, "w") do io
	for (i, val) in enumerate(P_final)
		println(io, "P[$i] = $val")
	end
end

# nodes are written as binary strings of length L, e.g. 0011
node_string(n) = string(n, base = 2, pad =L)
header = [("variable", "from", "to")]

rows_a = [(a[i], node_string(start[varis.alist[i]]), node_string(dest[varis.alist[i]])) for i in 1:length(varis.alist)]
writedlm(a_variables_file, vcat(header, rows_a))

rows_b = [(b[i], node_string(start[varis.blist[i]]), node_string(dest[varis.blist[i]])) for i in 1:length(varis.blist)]
writedlm(b_variables_file, vcat(header, rows_b))
