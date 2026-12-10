"""
    MixedModelComponent <: AbstractComponent

A component that adds a hierarchical relation between parameters according to a Linear Mixed Model (LMM) defined via `MixedModels.jl`.

All fields can be named. Works best with [`MultiSubjectDesign`](@ref).

# Fields
- `basis::Any`: an object, if accessed, provides a 'basis function', e.g. `hanning(40)::Vector`, this defines the response at a single event. It will be weighted by the model prediction. It is also possible to provide a function that evaluates to an `Vector` of `Vectors`, with the `design` as input to the function, the outer vector has to have `nrows(design)`, one for each event. The inner vector represents the basis functions which can be of different size (a ragged array). Alternatively, one can also return a Matrix with the second dimension representing `nrows(design)`. In the case of providing a function, one has to specify the `maxlength` as well in a tuple. E.g. `basis=(myfun,40)`, which would automatically cut the output of `myfun` to 40 samples. If your design depends on `rng`, e.g. because of `event_order_function=shuffle` or some special `SequenceDesign`, then you can provide a two-arguments function `(rng,design)->...`.
- `formula::Any`: Formula-object in the style of MixedModels.jl e.g. `@formula(0 ~ 1 + cond + (1|subject))`. The left-hand side is ignored.
- `β::Vector` Vector of betas (fixed effects), must fit the formula.
- `σs::Dict` Dict of random effect variances, e.g. `Dict(:subject => [0.5, 0.4])` or to specify correlation matrix `Dict(:subject=>[0.5,0.4,I(2,2)],...)`. Technically, this will be passed to the MixedModels.jl `create_re` function, which creates the θ matrices.
- `contrasts::Dict` (optional): Dict in the style of MixedModels.jl. Determines which coding scheme to use for which categorical variables. Default is empty which corresponds to dummy coding. For more information see <https://juliastats.org/StatsModels.jl/stable/contrasts>.

# Examples
```julia-repl
julia> MixedModelComponent(;
           basis = hanning(40),
           formula = @formula(0 ~ 1 + cond + (1 + cond|subject)),
           β = [1., 2.],
           σs= Dict(:subject => [0.5, 0.4]),
           contrasts=Dict(:cond => EffectsCoding())
       )
MixedModelComponent
  basis: Array{Float64}((40,)) [0.0, 0.006474868681043577, 0.02573177902642726, 0.0572719871733951, 0.10027861829824952, 0.1536378232452003, 0.21596762663442215, 0.28565371929847283, 0.3608912680417737, 0.43973165987233853  …  0.43973165987233853, 0.3608912680417737, 0.28565371929847283, 0.21596762663442215, 0.1536378232452003, 0.10027861829824952, 0.0572719871733951, 0.02573177902642726, 0.006474868681043577, 0.0]
  formula: StatsModels.FormulaTerm{StatsModels.ConstantTerm{Int64}, Tuple{StatsModels.ConstantTerm{Int64}, StatsModels.Term, StatsModels.FunctionTerm{typeof(|), Vector{StatsModels.AbstractTerm}}}}
  β: Array{Float64}((2,)) [1.0, 2.0]
  σs: Dict{Symbol, Vector{Float64}}
  contrasts: Dict{Symbol, EffectsCoding}
```

See also [`LinearModelComponent`](@ref), [`MultichannelComponent`](@ref).
"""
@with_kw struct MixedModelComponent <: AbstractComponent
    basis::Any
    formula::Any # e.g. 0~1+cond 
    β::Vector
    σs::Dict # Dict(:subject=>[0.5,0.4]) or to specify correlationmatrix Dict(:subject=>[0.5,0.4,I(2,2)],...)
    contrasts::Dict = Dict()
    offset::Int = 0
end
MixedModelComponent(basis, formula, β, σs, contrasts) =
    MixedModelComponent(basis, formula, β, σs, contrasts, 0)
"""
    LinearModelComponent <: AbstractComponent

A multiple regression component for one subject.

All fields can be named. Works best with [`SingleSubjectDesign`](@ref).

# Fields
- `basis::Any`: an object, if accessed, provides a 'basis function', e.g. `hanning(40)::Vector`, this defines the response at a single event. It will be weighted by the model prediction. It is also possible to provide a function that evaluates to an `Vector` of `Vectors`, with the `design` as input to the function, the outer vector has to have `nrows(design)`, one for each event. The inner vector represents the basis functions which can be of different size (a ragged array). Alternatively, one can also return a Matrix with the second dimension representing `nrows(design)`. In the case of providing a function, one has to specify the `maxlength` as well in a tuple. E.g. `basis=(myfun,40)`, which would automatically cut the output of `myfun` to 40 samples. If your design depends on `rng`, e.g. because of `event_order_function=shuffle` or some special `SequenceDesign`, then you can provide a two-arguments function `(rng,design)->...`.
- `formula::Any`: StatsModels `formula` object, e.g.  `@formula(0 ~ 1 + cond)` (left-hand side must be 0).
- `β::Vector` Vector of betas/coefficients, must fit the formula.
- `contrasts::Dict` (optional): Determines which coding scheme to use for which categorical variables. Default is empty which corresponds to dummy coding. For more information see <https://juliastats.org/StatsModels.jl/stable/contrasts>.
- `offset::Int = 0`: Can be used to shift the basis function in time (in samples).

# Examples
```julia-repl
julia> LinearModelComponent(;
           basis = hanning(40),
           formula = @formula(0 ~ 1 + cond),
           β = [1., 2.],
           contrasts = Dict(:cond => EffectsCoding())
       )
LinearModelComponent
  basis: Array{Float64}((40,)) [0.0, 0.006474868681043577, 0.02573177902642726, 0.0572719871733951, 0.10027861829824952, 0.1536378232452003, 0.21596762663442215, 0.28565371929847283, 0.3608912680417737, 0.43973165987233853  …  0.43973165987233853, 0.3608912680417737, 0.28565371929847283, 0.21596762663442215, 0.1536378232452003, 0.10027861829824952, 0.0572719871733951, 0.02573177902642726, 0.006474868681043577, 0.0]
  formula: StatsModels.FormulaTerm{StatsModels.ConstantTerm{Int64}, Tuple{StatsModels.ConstantTerm{Int64}, StatsModels.Term}}
  β: Array{Float64}((2,)) [1.0, 2.0]
  contrasts: Dict{Symbol, EffectsCoding}
```

See also [`MixedModelComponent`](@ref), [`MultichannelComponent`](@ref).
"""
@with_kw struct LinearModelComponent <: AbstractComponent
    basis::Any
    formula::Any # e.g. 0 ~ 1 + cond - left side must be "0"
    β::Vector
    contrasts::Dict = Dict()
    offset::Int = 0
    function LinearModelComponent(basis, formula, β, contrasts, offset)
        @assert isa(basis, Tuple{Function,Int}) "`basis` needs to be an `::Array` or a `Tuple(function::Function,maxlength::Int)`"
        @assert basis[2] > 0 "`maxlength` needs to be longer than 0"
        new(basis, formula, β, contrasts, offset)
    end
    LinearModelComponent(basis::Array, formula, β, contrasts, offset) =
        new(basis, formula, β, contrasts, offset)
end

# backwards compatability after introducing the `offset` field
LinearModelComponent(basis, formula, β, contrasts) =
    LinearModelComponent(basis, formula, β, contrasts, 0)

"""
    get_offset(AbstractComponent)

Should the `basis` be shifted? Returns c.offset for most components, if not implemented for a type, returns 0. Can be positive or negative, but has to be an Integer.
"""
get_offset(c::AbstractComponent)::Int = 0
get_offset(c::LinearModelComponent)::Int = c.offset
get_offset(c::MixedModelComponent)::Int = c.offset
get_offset(c::Vector{<:AbstractComponent}) = get_offset.(c)
get_offset(d::Dict{<:Char,<:Vector{<:AbstractComponent}}) =
    Dict(k => get_offset(v) for (k, v) in d)

maxoffset(c::Vector{<:AbstractComponent}) = maximum(get_offset.(c))
maxoffset(d::Dict{<:Char,<:Vector{<:AbstractComponent}}) = maximum(maxoffset.(values(d)))
minoffset(c::Vector{<:AbstractComponent}) = minimum(get_offset.(c))
minoffset(d::Dict{<:Char,<:Vector{<:AbstractComponent}}) = minimum(minoffset.(values(d)))



"""
    MultichannelComponent <: AbstractComponent

Projects a `AbstractComponent` to multiple "channels" via the `projection` vector.
    
Optionally, `noise` can be added to the source prior to projection.
By default a `MultichannelComponent` can be constructed using one of the following options for `projection`:
- `projection::AbstractVector`: Directly pass a custom projection vector.
- `projection::Pair{<:AbstractHeadmodel,String}`: Generate a projection vector by specifying which headmodel to use and which sources should be active.

# Fields
- `component::AbstractComponent`: The component that should be projected to the sensors.
- `projection::AbstractVector` or `projection::Pair{<:AbstractHeadmodel,String}`: Vector `p` that projects the (source) component `c[t]` (where `t` is time) to the sensors `s`.
    The length of `p` equals the number of sensors `s`. Typically, it is a slice of the leadfield matrix. `out[s,t] = p[s]*c[t]`.
- `noise::AbstractNoise` (optional): Noise added in the source space. Default is `NoNoise`.

# Examples
```julia-repl
julia> c1 = LinearModelComponent(; basis = p100(), formula = @formula(0 ~ 1), β = [1]);

julia> mc1 = UnfoldSim.MultichannelComponent(c1, [1, 2, -1, 3, 5, 2.3, 1])
MultichannelComponent
  component: LinearModelComponent
  projection: Array{Float64}((7,)) [1.0, 2.0, -1.0, 3.0, 5.0, 2.3, 1.0]
  noise: NoNoise NoNoise()

# Variant 2: Use a headmodel and specify a source
julia> c2 = LinearModelComponent(; basis = p300(), formula = @formula(0 ~ 1), β = [1]);

julia> hart = Hartmut();
Please cite: HArtMuT: Harmening Nils, Klug Marius, Gramann Klaus and Miklody Daniel - 10.1088/1741-2552/aca8ce

julia> mc2 = UnfoldSim.MultichannelComponent(c2, hart => "Right Occipital Pole")
MultichannelComponent
  component: LinearModelComponent
  projection: Array{Float64}((227,)) [-0.03461859471337842, -0.043210948035024246, 0.0037088347968313525, -0.014722528968861278, -0.0234889834534478, 0.02731807504242923, 0.038863688452528036, 0.1190531258070562, -0.09956890221613562, -0.0867729334438599  …  0.37435404409695094, -0.020863789022627942, 0.2562747872353551, -0.05777985212119245, 0.37104376432271147, -0.19446620423767172, 0.2590764703721096, -0.12923837607416555, 0.17328866903593113, 0.4703016561960567]
  noise: NoNoise NoNoise()
```

See also [`LinearModelComponent`](@ref), [`MixedModelComponent`](@ref).
"""
@with_kw struct MultichannelComponent <: AbstractComponent
    component::AbstractComponent
    projection::AbstractVector
    noise::AbstractNoise # optional
end

MultichannelComponent(c::AbstractComponent, p) =
    MultichannelComponent(c::AbstractComponent, p, NoNoise())

function MultichannelComponent(
    component::AbstractComponent,
    projection::Pair{<:AbstractHeadmodel,String},
    noise::AbstractNoise,
)
    ix = closest_src(projection[1], projection[2])
    mg = magnitude(projection[1])
    return MultichannelComponent(component, mg[:, ix], noise)
end


Base.length(c::MultichannelComponent) = length(c.component)

"""
    n_channels(c::AbstractComponent)

Return the number of channels for the given component `c`. By default = 1.
"""
n_channels(c::AbstractComponent) = 1

"""
    n_channels(c::MultichannelComponent)

For `MultichannelComponent` return the length of the projection vector.

"""
n_channels(c::MultichannelComponent) = length(c.projection)


"""
    n_channels(c::Vector{<:AbstractComponent})
    n_channels(c::Dict)

For a vector of `MultichannelComponent`s or a Dict of components, return the number of channels for the first component but assert all are of equal length.
"""
function n_channels(c::Vector{<:AbstractComponent})
    all_channels = n_channels.(c)
    @assert length(unique(all_channels)) == 1 "Error - projections of different channels cannot be different from each other."
    return all_channels[1]
end

function n_channels(components::Dict)
    all_channels = [n_channels(c) for c in values(components)]
    @assert length(unique(all_channels)) == 1 "Error - projections of different components have to be of the same output (=> channel) dimension"
    return all_channels[1]

end


"""
    get_basis([rng],c::AbstractComponent)

Return the basis of the component (typically `c.basis`). rng is optional and ignored, but exists to have the same interface as `get_basis(c,design)`.
"""
get_basis(c::AbstractComponent) = c.basis
get_basis(rng::AbstractRNG, c::AbstractComponent) = get_basis(c)


"""
     get_basis(c::AbstractComponent, design)
     get_basis(rng, c::AbstractComponent, design)
     
Evaluate the basis, if basis is a vector, directly returns it. If basis is a tuple `(f::Function, maxlength::Int)`, evaluate the function with input `design`. Cut the resulting vector or Matrix at `maxlength`.

To ensure the same design can be generated, `rng` should be the global simulation `rng`. If not specified, `MersenneTwister(1)` is used.
"""
get_basis(basis, design) = get_basis(MersenneTwister(1), basis, design)
get_basis(rng, c::AbstractComponent, design) = get_basis(rng, get_basis(c), design)
get_basis(rng, b::AbstractVector, design) = b


_get_basis_length(basis_out::AbstractMatrix) = size(basis_out, 2)
_get_basis_length(basis_out::AbstractVector{<:AbstractVector}) = length(basis_out)
_get_basis_length(basis_out) = error(
    "Component basis function needs to either return a Vector of vectors or a Matrix ",
)

function get_basis(rng::AbstractRNG, basis::Tuple{Function,Int}, design)
    f = basis[1]
    maxlength = basis[2]
    basis_out = applicable(f, rng, design) ? f(rng, design) : f(design)
    l = _get_basis_length(basis_out)

    @assert l == length(design) "Component basis function needs to either return a Matrix with dim(2) == length(design) [$l / $(length(design))], or a Vector of Vectors with length(b) == length(design) [$l / $(length(design))]. "
    limit_basis(basis_out, maxlength)
end

"""
    limit_basis(b::AbstractVector{<:AbstractVector}, maxlength)

    Cut all basis vectors to `maxlength` and pad them with 0s if they are shorter than `maxlength`.
"""
function limit_basis(b::AbstractVector{<:AbstractVector}, maxlength)

    # first cut off after maxlength
    b = limit_basis.(b, maxlength)
    # now fill up with 0's
    Δlengths = maxlength .- length.(b)

    b = pad_array.(b, Δlengths, 0)
    basis_out = reduce(hcat, b)

    return basis_out
end
limit_basis(b::AbstractVector{<:Number}, maxlength) = b[1:min(length(b), maxlength)]
limit_basis(b::AbstractMatrix, maxlength) = b[1:min(size(b, 1), maxlength), :]

Base.length(c::AbstractComponent) =
    isa(get_basis(c), Tuple) ? get_basis(c)[2] : length(get_basis(c))

"""
    maxlength(c::Vector{<:AbstractComponent}) = maximum(length.(c))
    maxlength(components::Dict) 

Return the maximum of the individual components' lengths.
"""
maxlength(c::Vector{<:AbstractComponent}) = maximum(length.(c))
maxlength(components::Dict) = maximum([maximum(length.(c)) for c in values(components)])

"""
    simulate_component(rng, c::AbstractComponent, simulation::Simulation)

By default call `simulate_component` with `(rng, c::Abstractcomponent, design::AbstractDesign)` instead of the whole simulation. This function exist solely to provide a "hook" if for a custom component something else than the design is necessary, e.g. a dependency on the onsets, noise or similar.
"""
simulate_component(rng, c::AbstractComponent, simulation::Simulation) =
    simulate_component(rng, c, simulation.design)

"""
    simulate_component(rng, c::LinearModelComponent, design::AbstractDesign)

Generate a linear model design matrix, weight it by the coefficients `c.β` and multiply the result with the given basis vector.

# Returns
- `Matrix{Float64}`: Simulated component for each event in the events data frame. The output dimensions are `length(get_basis(c)) x length(design)`.

# Examples
```julia-repl
julia> design = SingleSubjectDesign(; conditions = Dict(:cond => ["natural", "artificial"]));

julia> c = UnfoldSim.LinearModelComponent([0, 1, 1, 0], @formula(0 ~ 1 + cond), [1, 2], Dict());

julia> using StableRNGs

julia> simulate_component(StableRNG(1), c, design)
4×2 Matrix{Float64}:
 0.0  0.0
 3.0  1.0
 3.0  1.0
 0.0  0.0
```
"""
function simulate_component(rng, c::LinearModelComponent, design::AbstractDesign)
    events = generate_events(deepcopy(rng), design)
    X = generate_designmatrix(c.formula, events, c.contrasts)
    y = X * c.β

    return y' .* get_basis(deepcopy(rng), c, design)
end


"""
Helper function to generate a designmatrix from formula, events and contrasts.
"""
function generate_designmatrix(formula, events, contrasts)
    # special case, intercept only 
    # https://github.com/JuliaStats/StatsModels.jl/issues/269
    if formula.rhs == ConstantTerm(1)
        X = ones(nrow(events), 1)
    else
        if isempty(contrasts)
            m = StatsModels.ModelFrame(formula, events)
        else
            m = StatsModels.ModelFrame(formula, events; contrasts = contrasts)
        end
        X = StatsModels.modelmatrix(m)
    end
    return X
end

"""
    simulate_component(rng, c::MixedModelComponent, design::AbstractDesign, return_parameters = false)

Generate a MixedModel and simulate data according to the given parameters `c.β` and `c.σs`.


# Keyword arguments
- `return_parameters::Bool = false`: Can be used to return the per-event parameters used to weight the basis function. Sometimes useful to inspect what is simulated.

# Returns
- `Matrix{Float64}`: Simulated component for each event in the events data frame. The output dimensions are `length(get_basis(c)) x length(design)`.

# Notes
1) MixedModels/Sim does not allow simulation of data without white noise of the residuals. Because we want our own noise, we use the following trick to remove the MixedModels-Noise:
Practically, we upscale the specified `σs` by factor 10_000, and request a white-noise-level of `σ = 0.0001`.
Internally in MixedModels/Sim, `σs` are relative to `σ`, and thus are normalized correctly, while keeping the noise 10_000 times smaller than the random effects

We cannot exclude that this trick runs into strange numerical issues if the random effect `σs` are very large compared to the fixed effects.

2) Currently, it is not possible to use a different basis for fixed and random effects. If this is needed, some code-scaffold is available but commented out at the moment and requires a bit of implementation work.



# Examples
```julia-repl
julia> design = MultiSubjectDesign(; n_subjects = 2, n_items = 6, items_between = Dict(:cond => ["A", "B"]));

julia> c = UnfoldSim.MixedModelComponent([0, 1, 1, 0], @formula(0 ~ 1 + cond + (1|subject)), [1, 2], Dict(:subject => [2],), Dict());

julia> using StableRNGs

julia> simulate_component(StableRNG(1), c, design)
4×12 Matrix{Float64}:
 -0.0      -0.0       -0.0      -0.0       -0.0     -0.0       0.0       0.0      0.0       0.0      0.0       0.0
 -2.70645  -0.706388  -2.70632  -0.706482  -2.7066  -0.706424  0.325722  2.32569  0.325627  2.32564  0.325468  2.32565
 -2.70645  -0.706388  -2.70632  -0.706482  -2.7066  -0.706424  0.325722  2.32569  0.325627  2.32564  0.325468  2.32565
 -0.0      -0.0       -0.0      -0.0       -0.0     -0.0       0.0       0.0      0.0       0.0      0.0       0.0

julia> simulate_component(StableRNG(1), c, design, return_parameters = true)
1×12 Matrix{Float64}:
 -2.70645  -0.706388  -2.70632  -0.706482  -2.7066  -0.706424  0.325722  2.32569  0.325627  2.32564  0.325468  2.32565
```
"""
function simulate_component(
    rng,
    c::MixedModelComponent,
    design::AbstractDesign;
    return_parameters = false,
)
    events = generate_events(deepcopy(rng), design)

    # add the mixed models lefthandside
    lhs_column = :tmp_dv
    @assert string(lhs_column) ∉ names(events) "Error: Wow you are unlucky, we have to introduce a temporary lhs-symbol which we name ``:tmp_dv` - you seem to have a condition called `:tmp_dv` in your dataset as well. Please rename it!"
    f = FormulaTerm(Term(:tmp_dv), c.formula.rhs)
    events[!, lhs_column] .= 0

    # create dummy
    if isempty(c.contrasts)
        m = MixedModels.MixedModel(f, events)
    else
        m = MixedModels.MixedModel(f, events; contrasts = c.contrasts)
    end


    # empty epoch data
    #epoch_data_component = zeros(Int(length(c.basis)), length(design))

    # residual variance for lmm
    σ_lmm = 0.0001

    named_random_effects = weight_σs(c.σs, 1.0, σ_lmm)
    θ = createθ(m; named_random_effects...)
    @debug named_random_effects, θ, m.θ
    try
        simulate!(deepcopy(rng), m.y, m; β = c.β, σ = σ_lmm, θ = θ)
    catch e
        if isa(e, DimensionMismatch)
            @warn "Most likely your σs's do not match the formula!"
        elseif isa(e, ArgumentError)
            @warn "Most likely your β's do not match the formula!"
        end
        rethrow(e)
    end

    # in case the parameters are of interest, we will return those, not them weighted by basis
    b = return_parameters ? [1.0] : get_basis(deepcopy(rng), c, design)
    # in case get_basis returns a Matrix, it will be trial x time (or the transpose of it, we didnt check when writing this comment), thus we only need to scale each row by the scaling factor from the LMM
    # in case get_basis returns a Vector of length time, it needs to be "repeated" to a trial x time matrix and then scaled again. The kronecker product efficiently does that.
    if isa(b, AbstractMatrix)
        epoch_data_component = ((m.y' .* b))
    else
        epoch_data_component = kron(b, m.y')
    end
    return epoch_data_component
    #=
        else
            # iterate over each timepoint
            for t in eachindex(c.basis)

                # select weight from basis
                # right now, it is the same, but maybe changein thefuture?
                basis_β = c.basis[t]
                basis_σs = c.basis[t]


                # weight random effects by the basis function
                named_random_effects = weight_σs(c.σs, basis_σs, σ_lmm)

                θ = createθ(m; named_random_effects...)


                # simulate with new parameters; will update m.y
                simulate!(deepcopy(rng), m.y, m; β = basis_β .* c.β, σ = σ_lmm, θ = θ)

                # save data to array
                epoch_data_component[t, :] = m.y
            end
        end
        return epoch_data_component
    =#
end

"""
    simulate_component(rng, c::MultichannelComponent, design::AbstractDesign)

Return the projection of a `MultichannelComponent c` from "source" to "sensor" space.

# Returns
- `Array{Float64,3}`: Projected simulated component for each event in the events data frame. The output dimensions are `length(c.projection) x length(get_basis(c)) x length(design)`.

# Examples
```julia-repl
julia> design = SingleSubjectDesign(; conditions = Dict(:cond => ["natural", "artificial"]));

julia> c = LinearModelComponent(; basis = p100(), formula = @formula(0 ~ 1 + cond), β = [1, 0.5]);
julia> mc = UnfoldSim.MultichannelComponent(c, [1, 2, -1, 3, 5, 2.3, 1], PinkNoise());

julia> using StableRNGs

julia> simulate_component(StableRNG(1), mc, design)
7×14×2 Array{Float64, 3}:
[:, :, 1] =
  0.859626   1.16574   0.959523   0.757522   1.17639   1.82703   1.8185    2.2723    3.09948   2.0306    0.844521   0.503987   0.650896   0.579193
  1.71925    2.33147   1.91905    1.51504    2.35278   3.65406   3.63699   4.54459   6.19896   4.0612    1.68904    1.00797    1.30179    1.15839
 -0.859626  -1.16574  -0.959523  -0.757522  -1.17639  -1.82703  -1.8185   -2.2723   -3.09948  -2.0306   -0.844521  -0.503987  -0.650896  -0.579193
  2.57888    3.49721   2.87857    2.27257    3.52917   5.48109   5.45549   6.81689   9.29844   6.09179   2.53356    1.51196    1.95269    1.73758
  4.29813    5.82868   4.79761    3.78761    5.88194   9.13514   9.09248  11.3615   15.4974   10.153     4.2226     2.51994    3.25448    2.89596
  1.97714    2.68119   2.2069     1.7423     2.70569   4.20217   4.18254   5.22628   7.1288    4.67037   1.9424     1.15917    1.49706    1.33214
  0.859626   1.16574   0.959523   0.757522   1.17639   1.82703   1.8185    2.2723    3.09948   2.0306    0.844521   0.503987   0.650896   0.579193

[:, :, 2] =
 -0.772476  -1.3724   -0.604064   0.336333  -0.178552  -1.04784  -1.39647   0.573443  -0.0278636   0.110731   0.162222   0.244492   0.0724519  -1.87052
 -1.54495   -2.7448   -1.20813    0.672666  -0.357104  -2.09569  -2.79295   1.14689   -0.0557271   0.221462   0.324444   0.488983   0.144904   -3.74105
  0.772476   1.3724    0.604064  -0.336333   0.178552   1.04784   1.39647  -0.573443   0.0278636  -0.110731  -0.162222  -0.244492  -0.0724519   1.87052
 -2.31743   -4.1172   -1.81219    1.009     -0.535656  -3.14353  -4.18942   1.72033   -0.0835907   0.332192   0.486666   0.733475   0.217356   -5.61157
 -3.86238   -6.86201  -3.02032    1.68167   -0.892759  -5.23922  -6.98237   2.86721   -0.139318    0.553654   0.811109   1.22246    0.36226    -9.35261
 -1.77669   -3.15652  -1.38935    0.773566  -0.410669  -2.41004  -3.21189   1.31892   -0.0640862   0.254681   0.37311    0.562331   0.166639   -4.3022
 -0.772476  -1.3724   -0.604064   0.336333  -0.178552  -1.04784  -1.39647   0.573443  -0.0278636   0.110731   0.162222   0.244492   0.0724519  -1.87052
```
"""
function simulate_component(rng, c::MultichannelComponent, design::AbstractDesign)
    y = simulate_component(rng, c.component, design)

    # Generate the noise per trial from a single deep copy of the rng that is advanced
    # across trials, so that each trial gets independent noise (previously the noise was
    # re-drawn per trial from the same rng state, i.e. every trial received the identical
    # noise realization). Generating the noise per trial (rather than one batched,
    # reshaped realization for all trials) does not assume that the noise process can be
    # interrupted at arbitrary lengths, which is not guaranteed for all noise processes
    # (e.g. stateful noise that changes over the course of the experiment).
    _rng = deepcopy(rng)
    for trial = 1:size(y, 2)
        @views y[:, trial] .+= simulate_noise(_rng, c.noise, size(y, 1))
    end

    y_proj = kron(y, c.projection)
    return reshape(y_proj, length(c.projection), size(y)...)
end

"""
    weight_σs(σs::Dict, b_σs::Float64, σ_lmm::Float64)

Weight a `σs` Dict for MixedModels.jl by `b_σs`, a scaling factor typically from a `basis`.

Finally scales it again by `σ_lmm`, as a trick to simulate noise-free LMMs (see `MixedModelsComponent`)

In the future, we anticipate a function
    `function weight_σs(σs::Dict,b_σs::Dict,σ_lmm::Float64)`
where each `σs` entry can be weighted individually by a matching `b_σs`, but it is not implemented.

# Arguments
- `σs::Dict` = a Dict of random effects as output of MixedModels.create_re
- `b_σs::Float64` = a scaling factor, typically one entry of a basis function from a component
- `σ_lmm::Float64` = a scaling factor to simulate near-zero noise LMMs
# Returns
    `NamedTuple` of the weighted random effects

"""
function weight_σs(σs::Dict, b_σs::Float64, σ_lmm::Float64)
    #k = (collect(keys(σs))...,)
    #val = values(σs)

    keys = Symbol[]
    vals = LowerTriangular[]

    for (k, v) in σs

        scale = (x) -> b_σs ./ σ_lmm .* x

        if v[end] isa Matrix
            v = create_re.(scale(v[1:end-1])...; corrmat = v[end])
        else
            v = create_re.(scale(v)...;)
        end

        push!(keys, k)
        push!(vals, v)
    end

    named_random_effects = NamedTuple(keys .=> vals)

    return named_random_effects
end

#----

"""
    simulate_responses(
        rng,
        components::Vector{<:AbstractComponent},
        simulation::Simulation)

Simulate multiple component responses and accumulate them on a per-event basis.

# Returns
- `epoch_data`: `Matrix` (or `Array` in the multi-channel case) of combined simulated components.
    The output dimensions are `maxlength(components) x length(simulation.design)` for single-channel components and
    `n_channels(components) x maxlength(components) x length(simulation.design)` for multi-channel components.

# Examples
```julia-repl
julia> design = SingleSubjectDesign(; conditions = Dict(:cond => ["natural", "artificial"]));

julia> c1 = LinearModelComponent(; basis = p100(), formula = @formula(0 ~ 1 + cond), β = [1, 0.5]);
julia> c2 = LinearModelComponent(; basis = p300(), formula = @formula(0 ~ 1), β = [2]);

julia> simulation = Simulation(design, [c1, c2], UniformOnset(; width = 0, offset = 30), PinkNoise());

julia> using StableRNGs

julia> simulate_responses(StableRNG(1), [c1, c2], simulation)
44×2 Matrix{Float64}:
 0.0        0.0
 0.0        0.0
 0.0        0.0
 0.0        0.0
 0.0        0.0
 ⋮          
 0.352614   0.352614
 0.203907   0.203907
 0.0924246  0.0924246
 0.0233794  0.0233794
 0.0        0.0
```
"""
function simulate_responses(
    rng,
    components::Vector{<:AbstractComponent},
    simulation::Simulation{SimDataType},
) where {SimDataType}
    epoch_data = init_epoch_data(SimDataType, deepcopy(rng), components, simulation.design)
    simulate_responses!(rng, epoch_data, components, simulation)
    return epoch_data
end

function simulate_responses!(
    rng,
    epoch_data::AbstractArray,
    components::Vector,
    simulation::Simulation,
)
    for c in components
        simulate_and_add!(epoch_data, c, simulation, deepcopy(rng)) # TODO: `deepcopy` necessary?
    end
    return epoch_data
end


""" 
Initializes an Array with zeros. Returns either a 2-dimensional for component-length  x length(design), or a 3-D for channels x component-length x length(design)

"""
function init_epoch_data(SimDataType, rng, components, design)
    max_offset = maxoffset(components)
    min_offset = minoffset(components)
    range_offset = (max_offset - min_offset)
    # A MultichannelComponent always returns 3-D output, even with a single channel,
    # so check for its presence rather than counting channels.
    if any(
        c -> c isa MultichannelComponent,
        components isa Dict ? values(components) : components,
    )
        epoch_data = zeros(
            SimDataType,
            n_channels(components),
            maxlength(components) + range_offset,
            length(deepcopy(rng), design),
        )
    else
        epoch_data = zeros(
            SimDataType,
            maxlength(components) + range_offset,
            length(deepcopy(rng), design),
        )
    end
    return epoch_data
end

"""
    simulate_responses(
        rng,
        event_component_dict::Dict,
        s::Simulation)

Per event, simulate the components specified by the Dict, and return the epoched_data array.
Internally wraps the designs in a `SubselectDesign` for each event type, so that only the relevant trials are simulated.
If a `_` is present, it is ignored.

# Arguments
- `rng`: Random number generator.
- `event_component_dict::Dict`: Dictionary mapping character event types to Vector of components
- `s::Simulation`: Simulation object containing design and other parameters.    

"""
function simulate_responses(
    rng,
    event_component_dict::Dict,
    s::Simulation{SimDataType},
) where {SimDataType}
    #@debug rng.state
    epoch_data = init_epoch_data(SimDataType, deepcopy(rng), event_component_dict, s.design)
    #@debug rng.state
    evts = generate_events(deepcopy(rng), s.design)
    #@debug rng.state
    @debug size(epoch_data), size(evts)
    multichannel = any(c -> c isa MultichannelComponent, values(event_component_dict))
    for key in keys(event_component_dict)
        # we don't remember why we explicitly check for key == '_', maybe can be removed in future iterations
        if key == '_'
            continue
        end
        s_key = Simulation(
            s.design |> x -> SubselectDesign(x, key),
            event_component_dict,
            s.onset,
            s.noisetype,
        )
        ix = evts.event .== key
        if multichannel
            simulate_responses!(
                deepcopy(rng),
                @view(epoch_data[:, :, ix]),
                event_component_dict[key],
                s_key,
            )
        else
            #@debug sum(ix), size(simulate_responses(rng, event_component_dict[key], s_key)), key
            simulate_responses!(
                deepcopy(rng),
                @view(epoch_data[:, ix]),
                event_component_dict[key],
                s_key,
            )
        end
    end
    return epoch_data
end

"""
    simulate_and_add!(epoch_data::AbstractMatrix, c, simulation, rng)
    simulate_and_add!(epoch_data::AbstractArray, c, simulation, rng)

Helper function to call `simulate_component` and add it to a provided Array `epoch_data`.
"""
function simulate_and_add!(
    epoch_data::AbstractMatrix,
    component::AbstractComponent,
    simulation,
    rng,
)
    @debug "matrix"

    off = get_offset(component) - minoffset(simulation.components)


    @views epoch_data[(1+off):(length(component)+off), :] .+=
        simulate_component(rng, component, simulation)
end
function simulate_and_add!(
    epoch_data::AbstractArray,
    component::AbstractComponent,
    simulation,
    rng,
)
    @debug "3D Array"
    off = get_offset(component) - minoffset(simulation.components)
    @views epoch_data[:, (1+off):(length(component)+off), :] .+=
        simulate_component(rng, component, simulation)
end



"""
    DriftComponent <: AbstractComponent
A component that adds an evidence accumulation trace, following a specified sequential sampling model.

Works best with [`SequenceDesign`](@ref).

# Fields
- `max_length::Int`: maximum length of the simulated trace.
- `sfreq::Real`: sample frequency used to simulate the trace, used to evaluate the parameters in the model.
- `model`: Preconfigured sequential sampling model instance which defines the model to use to generate the trace, e.g. `KellyModel(drift_rate = "drift_rate")`. Fields specified as strings are resolved against the design columns per event.

# Examples
```julia-repl
# use the KellyModel and its default parameters to simulate traces from 0:1/500:1.0
sfreq=500
tEnd = 1.0
max_length = tEnd*sfreq;
DriftComponent(
    max_length,
    sfreq,
    KellyModel())
```

"""
struct DriftComponent <: AbstractComponent
    max_length::Int
    sfreq::Real
    model::Any
end
"""
    simulate_component(rng, c::DriftComponent, design::AbstractDesign)

Generate evidence accumulation traces based on the model specified in `c::DriftComponent` and (optionally) parameters from `design::AbtractDesign`

# Returns
- `Matrix{Float64}`: Simulated component for each event in the events data frame. The output dimensions are `c.max_length x size(events, 1)`.

# Examples
```julia-repl
# use the KellyModel and its default parameters to simulate traces from 0:1/500:1.0
julia> c = DriftComponent(500, 500, KellyModel());

julia> design_single = SingleSubjectDesign(conditions = Dict(:drift_rate => [0.5, 0.8], :condition => [1]));

julia> design_seq = SequenceDesign(design_single,"SCR_");

julia> simulate_component(StableRNG(1),c,design_seq)
500×6 Matrix{Float64}:
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 0.0  0.0  0.0  0.20425   0.0242167  0.0
 ⋮                                  ⋮
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
 0.0  0.0  0.0  0.0       0.0        0.0
```
"""
function UnfoldSim.simulate_component(rng, c::DriftComponent, design::AbstractDesign)
    _, traces = simulate_drift_component(deepcopy(rng), c, design)
    return traces
end
"""
    calculate_response_times_for_ssm(rng, component::DriftComponent, design::AbstractDesign)

Generate response times of the evidence accumulation by using the model and its parameters specified in the component.

Important: specify the same rng as in `simulate_component(rng, component::DriftComponent, design::AbstractDesign)` to ensure that the response times match the generated traces. 

# Arguments
- `rng::AbstractRNG`: Random seed to ensure the same traces are created as in the use of the [`simulate_component`](@ref) function.
- `component::DriftComponent`: Component to specify the model and its parameters to simulate the evidence accumulation.
- `design::AbstractDesign`: Design for which the response times are simulated. To only generate rts for the drift component events, pass the corresponding `UnfoldSim.SubselectDesign`.

# Returns
- `Vector{Float64}`: Simulated response times for each event in the events data frame. The output dimension is `size(events, 1)`.

```julia-repl
# use the KellyModel and its default parameters to simulate traces from 0:1/500:1.0
julia> c = DriftComponent(500, 500, KellyModel());

julia> design_single = SingleSubjectDesign(conditions = Dict(:drift_rate => [0.5, 0.8], :condition => [1]));

julia> design_seq = SequenceDesign(design_single,"SCR_");

julia> sub_design = SubselectDesign(design_seq, 'C');

julia> UnfoldSim.calculate_response_times_for_ssm(StableRNG(1),c,sub_design)
2-element Vector{Float64}:
 291.53516402920155
 403.2249117520565
```
"""
function calculate_response_times_for_ssm(rng, component::DriftComponent, design::AbstractDesign)
    rts, _ = simulate_drift_component(deepcopy(rng), component, design)
    return rts
end
Base.length(c::DriftComponent) = c.max_length
"""
    get_model_parameter(rng, evt, d::Dict)

Construct a parameter dictionary of parameter names and values, resolving each value recursively.
"""
function get_model_parameter(rng, evt, d::Dict)
    result_parameter = Dict()
    for key in keys(d)
        result_parameter[key] = get_model_parameter(rng, evt, d[key])
    end
    return result_parameter
end
"""
    get_model_parameter(rng, evt, val)

Default method: returns the value unchanged.
"""
get_model_parameter(rng, evt, val) = val
"""
    get_model_parameter(rng, evt, val::String)

Returns the value of the events data frame column named by the string, i.e. resolves a model
parameter specified as a string from the conditions in the events data frame.
"""
get_model_parameter(rng, evt, val::String) = evt[val]
