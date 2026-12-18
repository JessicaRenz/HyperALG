# Tests for HyperALG
#
# Run from the repository folder:
#   julia --project=. test/runtests.jl

using Test

include(joinpath(@__DIR__, "..", "src", "HyperALG.jl"))

const REPO = joinpath(@__DIR__, "..")

# runs all steps of HyperALG for a data file and returns the final polynomials and the variables
function hyperalg(data_path, L)
	transitions = possible_transitions(L)
	edges_list = edges(L, transitions.n_partners, transitions.cumulative_partners, transitions.partners)
	start = edges_list.start
	dest = edges_list.dest
	varis = define_variables(L, start, dest)
	N = read_data(L, data_path)
	As = A_polynomials(L, varis.R, varis.a, varis.b, N, start, dest, varis.alist, varis.blist)
	P = polynomial_system(L, varis.R, varis.a, varis.b, As, start, dest, varis.alist, varis.blist)
	P_red = remove_variables(start, dest, L, varis.a, varis.alist, varis.b, varis.blist, P.P_list, P.Pb_list, P.index_list)
	return (P = remove_polynomials(P_red, L), a = varis.a, b = varis.b, start = start, dest = dest)
end

# writes the given lines to a temporary file and returns its path
function tempdata(lines)
	path, io = mktemp()
	write(io, lines)
	close(io)
	return path
end

@testset "HyperALG" begin

	@testset "Hypercube structure" begin
		@test binary2number("0000", 4) == 0
		@test binary2number("0101", 4) == 5
		@test binary2number("1111", 4) == 15
		for L in 2:5
			t = possible_transitions(L)
			e = edges(L, t.n_partners, t.cumulative_partners, t.partners)
			@test length(e.start) == L * 2^(L - 1)					# number of edges of the hypercube
			@test all(count_ones.(e.dest .⊻ e.start) .== 1)			# every edge flips exactly one bit
			@test all(e.dest .> e.start)							# every edge adds a feature
		end
	end

	@testset "Reading data" begin
		N = read_data(3, tempdata("001\n001\n100\n101\n"))
		@test sum(N) ≈ 1
		@test N[0b001 + 1] ≈ 0.5
		@test N[0b100 + 1] ≈ 0.25

		# empty lines, surrounding whitespace and Windows line endings are ignored
		@test read_data(3, tempdata("\n001 \r\n  001\r\n\n100\r\n101\n\n")) == N

		@test_throws ErrorException read_data(3, tempdata("001\n0a1\n"))	# invalid character
		@test_throws ErrorException read_data(3, tempdata("001\n0011\n"))	# wrong length
		@test_throws ErrorException read_data(3, tempdata("\n\n"))		# no data
	end

	@testset "Mathematical consistency" begin
		for L in 2:5
			# a data set that contains every node, some of them several times
			lines = [string(n, base = 2, pad = L) for n in 0:2^L-1 for _ in 1:(n % 3 + 1)]
			data = tempdata(join(lines, "\n"))
			res = hyperalg(data, L)

			# one a-variable per edge that does not end in 1...1, one b-variable per edge that does not start in 0...0
			@test length(res.a) == L * 2^(L - 1) - L
			@test length(res.b) == L * 2^(L - 1) - L

			# after eliminating one a-variable per node (outgoing a's sum to 1) and one b-variable per node
			# (incoming b's sum to 1), L*2^(L-1) - 2^L + 1 a-variables and as many b-variables remain
			n_free = L * 2^(L - 1) - 2^L + 1
			used = unique(vcat([vars(p) for p in res.P]...))
			@test count(v -> v in res.a, used) <= n_free
			@test count(v -> v in res.b, used) <= n_free
			@test length(used) == 2 * n_free			# for this data set, all remaining variables occur

			# only the proportions matter: duplicating every sample does not change the polynomials
			@test hyperalg(tempdata(join(vcat(lines, lines), "\n")), L).P == res.P

			# the number of polynomials only depends on L, not on the data
			@test length(hyperalg(tempdata(string(0, base = 2, pad = L)), L).P) == length(res.P)
		end
	end

	# regression tests: the polynomials for the example data sets must not change
	@testset "Unchanged results for $name" for name in ["toy", "ovarian"]
		L = name == "toy" ? 3 : 4
		res = hyperalg(joinpath(REPO, "input", "$name.txt"), L)

		# the reference is parsed into polynomials, so the test does not depend on how Oscar prints the terms
		reference = map(eachline(joinpath(@__DIR__, "reference", "polynomials_$name.txt"))) do line
			f = eval(:((a, b) -> $(Meta.parse(split(line, " = ")[2]))))
			Base.invokelatest(f, res.a, res.b)
		end
		@test res.P == reference
	end

	@testset "Command line script" begin
		outdir = mktempdir()
		julia = Base.julia_cmd()
		script = joinpath(REPO, "run_HyperALG.jl")
		project = Base.active_project()

		@test success(`$julia --project=$project $script $(joinpath(REPO, "input", "toy.txt")) $outdir`)
		@test readlines(joinpath(outdir, "polynomials_toy.txt")) == readlines(joinpath(@__DIR__, "reference", "polynomials_toy.txt"))
		a_lines = readlines(joinpath(outdir, "a_variables_toy.txt"))
		@test a_lines[1] == "variable\tfrom\tto"
		@test a_lines[2] == "a[1]\t000\t100"

		# wrong input: the script stops with an error instead of writing results
		bad = tempdata("001\n0011\n")
		@test !success(pipeline(`$julia --project=$project $script $bad $outdir`, stderr = devnull))
		@test !success(pipeline(`$julia --project=$project $script`, stdout = devnull))
	end
end
