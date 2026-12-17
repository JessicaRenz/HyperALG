using CSV
using DataFrames

polynomials_input = "polynomials.txt"
parameter_input = "results_optimization.csv"

poly_equ = String[]
open(polynomials_input, "r") do io 
    for poly in eachline(io)
        push!(poly_equ,poly)
    end
end

poly_string = String[]
for poly in poly_equ 
    poly_neu = split(poly, '=')[2]
    push!(poly_string, poly_neu)
end

functions = Function[]
for poly in poly_string
    func_string = "(a,b) ->"* poly
    func = eval(Meta.parse(func_string))
    push!(functions, func)
end

params = Vector{Float64}[]
df = DataFrame(CSV.File(parameter_input))
df_new = df[:,60:end]
df_new = min.(df_new,1)
df_new = max.(df_new,0)
for i in 1:nrow(df_new)
    param_row = Vector(df_new[i,:])
    push!(params, param_row)
end

deviations = Vector{Float64}[]
for i in 1:length(params)
    results_dev = Float64[]
    params_eval = params[i]
    a_test = params_eval[1:28]
    b_test = params_eval[29:end]
    for j in 1:length(functions)
        func_eval = functions[j]
        result = func_eval(a_test,b_test)
        push!(results_dev,result)
    end
    push!(deviations, results_dev)
end

deviations_rounded = [round.(vec, digits=8) for vec in deviations]
column_names = ["poly$i" for i in 1:length(deviations[1])]
matrix_dev = permutedims(hcat(deviations...))
df_results = DataFrame(matrix_dev,column_names)
matrix_dev_rounded = permutedims(hcat(deviations_rounded...))
df_results_rounded = DataFrame(matrix_dev_rounded,column_names)


CSV.write("deviations.csv",df_results)
CSV.write("deviations_rounded_8digits.csv",df_results_rounded)