module TestMOIDAQP

import DAQP 
using MathOptInterface
using Test

const MOI = MathOptInterface

const OPTIMIZER = MOI.instantiate(
    MOI.OptimizerWithAttributes(DAQP.Optimizer),
)

const BRIDGED = MOI.instantiate(
    MOI.OptimizerWithAttributes(DAQP.Optimizer),
    with_bridge_type = Float64,
)

# See the docstring of MOI.Test.Config for other arguments.
const CONFIG = MOI.Test.Config(
    # Modify tolerances as necessary.
    atol = 1e-6,
    rtol = 1e-6,
    # Use MOI.LOCALLY_SOLVED for local solvers.
    optimal_status = MOI.OPTIMAL,
    # Pass attributes or MOI functions to `exclude` to skip tests that
    # rely on this functionality.
    exclude = Any[MOI.VariableName, MOI.delete],
)

"""
    runtests()

This function runs all functions in the this Module starting with `test_`.
"""
function runtests()
    for name in names(@__MODULE__; all = true)
        if startswith("$(name)", "test_")
            @testset "$(name)" begin
                getfield(@__MODULE__, name)()
            end
        end
    end
end

"""
    test_runtests()

This function runs all the tests in MathOptInterface.Test.

Pass arguments to `exclude` to skip tests for functionality that is not
implemented or that your solver doesn't support.
"""
function test_runtests()
    MOI.Test.runtests(
        BRIDGED,
        CONFIG,
        exclude = [ # Bin only supported for strictly convex objective in DAQP
            "test_constraint_ZeroOne_",
            "test_variable_solve_ZeroOne_",
            "test_cpsat_",
            "test_linear_Indicator_ON_ONE",
            "test_solve_ObjectiveBound_MAX_SENSE_IP",
            "test_solve_ObjectiveBound_MIN_SENSE_IP",
            "test_solve_SOS2_",
            "test_variable_solve_Integer_with_",
        ],
        exclude_tests_after = v"1.22.0",
    )
    return
end

"""
    test_SolverName()

You can also write new tests for solver-specific functionality. Write each new
test as a function with a name beginning with `test_`.
"""
function test_SolverName()
    @test MOI.get(DAQP.Optimizer(), MOI.SolverName()) == "DAQP"
    return
end

"""
    test_row_index_integer_width()

Row indices must not be dispatched on `Int`. On 32-bit platforms `Int === Int32`,
while MOI index values and attributes such as `MOI.NumberOfVariables` are `Int64`
on every platform, so mixing the two (e.g. `row - n`) promotes the row index to
`Int64` and no `::Int` method matches. See DAQP.jl issue #25.
"""
function test_row_index_integer_width()
    @test fieldtype(DAQP.Optimizer, :rows) == Dict{Int64,Int64}
    idxmap = typeof(MOI.Utilities.IndexMap())
    affine = MOI.ScalarAffineFunction{Cdouble}
    interval = MOI.Interval{Cdouble}
    for T in (Int32, Int64)
        @test hasmethod(DAQP.extract_offset, Tuple{Vector{Cdouble},T,affine})
        @test hasmethod(DAQP.extract_offset, Tuple{Vector{Cdouble},T,MOI.VariableIndex})
        @test hasmethod(DAQP.extract_A, Tuple{Matrix{Cdouble},affine,T,idxmap})
        @test hasmethod(DAQP.extract_A, Tuple{Matrix{Cdouble},MOI.VariableIndex,T,idxmap})
        @test hasmethod(DAQP.extract_b,
                        Tuple{Vector{Cdouble},Vector{Cdouble},Vector{Cint},T,affine,interval})
        @test hasmethod(DAQP.extract_b,
                        Tuple{Vector{Cdouble},Vector{Cdouble},Vector{Cint},T,MOI.VariableIndex,interval})
        @test hasmethod(DAQP.extract_b,
                        Tuple{Vector{Cdouble},Vector{Cdouble},Vector{Cint},T,interval})
    end
    return
end

"""
    test_NumberOfVariables()

`MOI.NumberOfVariables` and `MOI.ResultCount` are queried directly on the
`DAQP.Optimizer` (a cached/bridged optimizer answers them from its own cache, so
`MOI.Test` never reaches these methods). Their specified return types differ:
`NumberOfVariables` returns `Int64`, while `ResultCount` returns the native
`Int`, including on 32-bit platforms.
"""
function test_NumberOfVariables()
    opt = DAQP.Optimizer()
    @test MOI.get(opt, MOI.NumberOfVariables()) === Int64(0)
    @test MOI.get(opt, MOI.ResultCount()) === Int(0)

    # min 0.5*(x1^2+x2^2) s.t. x1 >= 1, x2 >= 1, x1+x2 <= 5
    src = MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Cdouble}())
    x = MOI.add_variables(src, 2)
    MOI.set(src, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    obj = MOI.ScalarQuadraticFunction(
        [MOI.ScalarQuadraticTerm(1.0, xi, xi) for xi in x],
        MOI.ScalarAffineTerm{Cdouble}[],
        0.0,
    )
    MOI.set(src, MOI.ObjectiveFunction{typeof(obj)}(), obj)
    for xi in x
        MOI.add_constraint(src, xi, MOI.GreaterThan(1.0))
    end
    MOI.add_constraint(src, sum(1.0 * xi for xi in x), MOI.LessThan(5.0))
    idxmap = MOI.copy_to(opt, src)

    @test MOI.get(opt, MOI.NumberOfVariables()) === Int64(2)
    MOI.optimize!(opt)
    @test MOI.get(opt, MOI.ResultCount()) === Int(1)
    @test MOI.get(opt, MOI.TerminationStatus()) == MOI.OPTIMAL
    @test MOI.get(opt, MOI.VariablePrimal(), idxmap[x[1]]) ≈ 1.0 atol = 1e-6
    @test MOI.get(opt, MOI.VariablePrimal(), idxmap[x[2]]) ≈ 1.0 atol = 1e-6

    MOI.empty!(opt)
    @test MOI.get(opt, MOI.NumberOfVariables()) === Int64(0)
    @test MOI.get(opt, MOI.ResultCount()) === Int(0)
    return
end

"""
    test_exitflags_have_MOI_status()

Every exit flag from DAQPBase must map to an MOI status, since a missing one
gives a `KeyError` when the status is queried. The exception is
`Constrained_Point`, which is only returned for hierarchical QPs.
"""
function test_exitflags_have_MOI_status()
    for (flag, status) in DAQP.flag2status
        status == :Constrained_Point && continue
        @test haskey(DAQP.DAQPtoMOITerminationStatus, flag)
        @test haskey(DAQP.DAQPtoMOIPrimalStatus, flag)
        @test haskey(DAQP.DAQPtoMOIDualStatus, flag)
    end
    return
end

"""
    test_time_limit_with_incumbent()

When branch and bound is stopped by a time limit after an integer-feasible
solution has been found, that solution is returned without proof of optimality.
"""
function test_time_limit_with_incumbent()
    n = 60
    L = [sin(i * j + i^2) for i in 1:n, j in 1:n]
    H = L' * L
    for i in 1:n
        H[i, i] += 0.1
    end
    f = -H * [0.5 + 0.1 * cos(3i) for i in 1:n] # fractional relaxation

    model = MOI.instantiate(DAQP.Optimizer; with_cache_type = Float64)
    MOI.set(model, MOI.TimeLimitSec(), 0.5)
    x = MOI.add_variables(model, n)
    MOI.add_constraint.(model, x, MOI.ZeroOne())
    MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    obj = MOI.ScalarQuadraticFunction(
        [MOI.ScalarQuadraticTerm(H[i, j], x[i], x[j]) for i in 1:n for j in i:n],
        MOI.ScalarAffineTerm.(f, x),
        0.0,
    )
    MOI.set(model, MOI.ObjectiveFunction{typeof(obj)}(), obj)
    MOI.optimize!(model)

    @test MOI.get(model, MOI.RawStatusString()) == "Feasible"
    @test MOI.get(model, MOI.TerminationStatus()) == MOI.OTHER_LIMIT
    @test MOI.get(model, MOI.PrimalStatus()) == MOI.FEASIBLE_POINT
    @test MOI.get(model, MOI.DualStatus()) == MOI.UNKNOWN_RESULT_STATUS
    xval = MOI.get.(model, MOI.VariablePrimal(), x)
    @test all(min.(abs.(xval), abs.(xval .- 1)) .< 1e-5)
    return
end

end # module TestMOIDAQP 

# This line at tne end of the file runs all the tests!
TestMOIDAQP.runtests()
