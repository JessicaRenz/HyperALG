# Case study: ovarian cancer data with L = 4 (Section 3.2 of the paper)
#
# 1. Creates the 28 HyperALG polynomials for input/ovarian.txt (using src/HyperALG.jl).
# 2. Substitutes the parameter values of HyperLAU, HyperTraPS and HyperHMM (Table 1 of
#    the paper) into the polynomials and prints the deviations from zero (Table 3).
#
# Run from the repository folder:
#   julia --project="Case Studies" "Case Studies/Ovarian_L4.jl"


include(joinpath(@__DIR__, "..", "src", "HyperALG.jl"))

using Printf

#------Input data -----

data_path = joinpath(@__DIR__, "..", "input", "ovarian.txt")
L = 4

# Set to true to also compute a Groebner basis of the ideal (not needed for Table 3)
compute_groebner = false

#------- Create the HyperALG polynomials --------

transitions = possible_transitions(L)
edges_list = edges(L, transitions.n_partners, transitions.cumulative_partners, transitions.partners)
start = edges_list.start
dest = edges_list.dest

varis = define_variables(L, start, dest)
a = varis.a
b = varis.b

N = read_data(L, data_path)
As = A_polynomials(L, varis.R, a, b, N, start,dest, varis.alist, varis.blist)
P = polynomial_system(L, varis.R, a, b, As, start, dest, varis.alist, varis.blist)
P_red = remove_variables(start, dest, L, a, varis.alist, b, varis.blist, P.P_list, P.Pb_list, P.index_list)
P_final = remove_polynomials(P_red, L)

println("Created $(length(P_final)) polynomials for L=$L")

if compute_groebner
	I = ideal(P_final)
	G = groebner_basis(I)
	println("Groebner basis has $(length(G)) elements")
end

#------- Parameter values from Table 1 of the paper -----
#The order of the entries is a[1], ... , a[28] and b[1], ... , b[28] as written by run_HyperALG.jl to a_variables_ovarian.txt and b_variables_ovarian.txt.

models = [
	"HyperLAU" => (
		a = [0.5024, 0.1398, 0.2157, 0.1421, 0.4973, 0.0468, 0.4559, 0.21, 0.052, 0.738, 1, 0, 0.2425, 0.5212, 0.2363, 0.2365, 0.7635, 0.7596, 0.2404, 0.8707, 0, 0.1293, 0, 1, 0.0005, 0.9995, 0.558, 0.442],
		b = [0.5206, 0.1785, 0.2872, 1, 0.1418, 0.7128, 0.5543, 0.0054, 0.0717, 0.8582, 0.8215, 0.0426, 0.5939, 0.1945, 0.4005, 0.0515, 0.9283, 0, 0.4794, 0.0025, 0.3353, 0.0014, 0.1104, 0.3992, 0.8041, 0.9549, 0.2202, 0.3291],
	),
		"HyperTraPS" => (
		a = [0.4684, 0.0771, 0.2561, 0.1984, 0.6125, 0.081, 0.3065, 0.0092, 0.0006, 0.9902, 0.9538, 0.0462, 0.2878, 0.703, 0.0092, 0.309, 0.691, 0.1093, 0.8907, 0.8249, 0.0733, 0.1018, 0.908, 0.092, 0.0115, 0.9885, 0.9771, 0.0229],
		b = [0.7082, 1, 0.1874, 0.1257, 0.0863, 0.8126, 0.8814, 0.2524, 0.0527, 0.9137, 0, 0.0192, 0.1839, 0.0093, 0.5637, 0.0878, 0.9476, 0.8743, 0.2918, 0.9123, 0.0557, 0, 0.0629, 0.3286, 0.9907, 0.0685, 0.1652, 0.4184],
	),
	"HyperHMM" => (
		a = [0.5013, 0.1432, 0.2133, 0.1422, 0.2438, 0.1703, 0.5859, 0.0761, 0.2731, 0.6508, 0.9795, 0.0205, 0.7309, 0.1564, 0.1127, 0.5252, 0.4748, 0.6199, 0.3801, 0.7483, 0.0559, 0.1958, 0.0177, 0.9823, 0.0249, 0.9751, 0.5872, 0.4128],
		b = [0.2609, 0.5996, 0.3751, 0.3664, 0.7221, 0.6249, 0.5562, 0.0847, 0.2182, 0.2779, 0.4004, 0.0956, 0.3521, 0.1502, 0.5632, 0.0544, 0.7818, 0.6336, 0.7391, 0.0108, 0.3335, 0.0035, 0.1103, 0.3914, 0.8463, 0.8936, 0.2216, 0.3326],
	),
]

#------- Substitute the values int all polynomials (Table 3)

deviations = Dict{String, Vector{Float64}}()
for (name, values) in models
	vals = QQ.(rationalize.(vcat(values.a, values.b)))
	deviations[name] = [Float64(evaluate(p,vals)) for p in P_final]
end

println("\n Deviations from zero after substituting the values (rounded to four decimal places):")
@printf("%-6s", "P")
for (name, _) in models
	@printf("%12s", name)
end
println()
for i in 1:length(P_final)
	@printf("%-6s", "P[$i]")
	for (name, _) in models
		@printf("%12.4f", deviations[name][i])
	end
	println()
end
