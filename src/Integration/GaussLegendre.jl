module GaussLegendre

    import ..Integrators
    import ....Numerics.LegendrePolynomials as Polynomials
    import ....Numerics.NewtonRaphson as NewtonRaphson

    ##################### Gauss Legendre #####################
    struct GaussLegendreData
        x::Vector{Float64}
        w::Vector{Float64}

        GaussLegendreData(N::Int) = begin
            if (N > 0)
                narray = Float64.(1:N)
                x = zeros(N)

                # generate legpol
                leg_dleg_N(x) = Polynomials.legendre_poly_and_deriv(x, N)

                # find zeros
                x_guesses = cos.((narray .- 0.25) .* (pi / (N + 0.5)))
                
                len = length(x_guesses)
                for i = 1:len
                    x[len-i+1] = NewtonRaphson.find_roots(leg_dleg_N, x_guesses[i], 1E-12)
                end

                # generate weights
                w = 2.0 / (N + 1.0)^2 .* ((1.0 .- x.^2) ./ (Polynomials.legendre_poly.(x, N+1)).^2)

                return new(x, w)
            else
                return new(Float64[], Float64[])
            end
        end
    end    

    struct GaussLegendreIntegrator <: Integrators.Integrator
        data::GaussLegendreData

        GaussLegendreIntegrator(N::Int) = begin
            return new(GaussLegendreData(N))
        end
    end


    ##################### Gauss Legendre, folded half period #####################
    # ∫_0^π dφ f(cos φ) ≈ Σ w_i f(x_i), x_i = cos φ_i: GL with 2N nodes on [0, 2π] folded onto [0, π]
    # (mirror nodes 2π − φ give the same cos φ), N nodes clustered at φ = 0 (x = 1)
    struct GaussLegendreFoldedData
        x::Vector{Float64}
        w::Vector{Float64}

        GaussLegendreFoldedData(N::Int) = begin
            gl_data = GaussLegendreData(2 * N)
            lower_half = findall(gl_data.x .< 0.0)

            x = cos.(pi .* (gl_data.x[lower_half] .+ 1.0))
            w = pi .* gl_data.w[lower_half]

            return new(x, w)
        end
    end

    struct GaussLegendreFoldedIntegrator <: Integrators.Integrator
        data::GaussLegendreFoldedData

        GaussLegendreFoldedIntegrator(N::Int) = begin
            return new(GaussLegendreFoldedData(N))
        end
    end

    const GaussLegendreRule = Union{GaussLegendreIntegrator, GaussLegendreFoldedIntegrator}


    ##################### Integration functions #####################

    function integrate(integrator::GaussLegendreRule, f::Function)
        sum::ComplexF64 = 0
        for i = 1:length(integrator.data.x)
            sum += integrator.data.w[i] * f(integrator.data.x[i])
        end

        return sum
    end

    function integrate_vector_entrywise(integrator::GaussLegendreRule, f::Function)
        x = integrator.data.x
        w = integrator.data.w

        sum = w[1] * f(x[1])
        for i = 2:length(x)
            sum += w[i] * f(x[i])
        end

        return sum
    end

    function integrate_vector_entrywise!(out::AbstractArray{<:Number}, f_buffer::AbstractArray{<:Number}, integrator::GaussLegendreRule, f::Function)
        x = integrator.data.x
        w = integrator.data.w

        fill!(out, zero(eltype(out)))
        for i = 1:length(x)
            f(f_buffer, x[i])   # f_buffer[i, a] = f(x_i) at each i, a
            out .+= w[i] .* f_buffer
        end

        return out
    end

    function integrate(integrator::GaussLegendreIntegrator, f::Function, a::Number, b::Number)
        sum::ComplexF64 = 0
        for i = 1:length(integrator.data.x)
            sum += integrator.data.w[i] * f(((b - a) * integrator.data.x[i] + a + b) / 2.0)
        end

        return (b - a) / 2.0 * sum
    end

    function integrate_vector_entrywise(integrator::GaussLegendreIntegrator, f::Function, a::Number, b::Number)
        x = integrator.data.x
        w = integrator.data.w

        h = (b - a) / 2.0
        m = (a + b) / 2.0

        sum = w[1] * f(h * x[1] + m)
        for i = 2:length(x)
            sum += w[i] * f(h * x[i] + m)
        end

        return h * sum
    end

    function integrate_vector_entrywise!(out::AbstractArray{<:Number}, f_buffer::AbstractArray{<:Number}, integrator::GaussLegendreIntegrator, f::Function, a::Number, b::Number)
        x = integrator.data.x
        w = integrator.data.w

        h = (b - a) / 2.0
        m = (a + b) / 2.0

        fill!(out, zero(eltype(out)))
        for i = 1:length(x)
            f(f_buffer, h * x[i] + m)   # f_buffer[i, a] = f(h * x[i] + m) at each i, a
            out .+= (h * w[i]) .* f_buffer
        end

        return out
    end

    function integrate_logspaced(integrator::GaussLegendreIntegrator, f::Function, a::Number, b::Number)
        sum::ComplexF64 = 0.0
        
        A = - log(a * b) / log(b / a)
        B = 2.0 / log(b / a)

        for i = 1:length(integrator.data.x)
            z = exp((integrator.data.x[i] - A)/B)
            sum += f(z) * z * integrator.data.w[i]
        end

        return sum / B
    end

    function integrate_vector_entrywise_logspaced(integrator::GaussLegendreIntegrator, f::Function, a::Number, b::Number)
        x = integrator.data.x
        w = integrator.data.w
        
        A = - log(a * b) / log(b / a)
        B = 2.0 / log(b / a)

        z = exp((x[1] - A)/B)
        sum = f(z) * z * w[1]
        for i = 2:length(x)
            z = exp((x[i] - A)/B)
            sum += f(z) * z * w[i]
        end

        return sum ./ B
    end

    function get_logspaced_grid_matching(integrator::GaussLegendreIntegrator, a::Number, b::Number)  # TODO move to base module
        A = - log(a * b) / log(b / a)
        B = 2.0 / log(b / a)
        
        grid = zeros(typeof(integrator.data.x[1]), size(integrator.data.x))
        for i in eachindex(integrator.data.x)
            grid[i] = exp((integrator.data.x[i] - A)/B)
        end

        return grid
    end

    function get_logspaced_jacobian_matching(integrator::GaussLegendreIntegrator, a::Number, b::Number) #TODO check this is correct
        A = - log(a * b) / log(b / a)
        B = 2.0 / log(b / a)

        jacobian = zeros(typeof(integrator.data.x[1]), size(integrator.data.x))
        for i in eachindex(integrator.data.x)
            jacobian[i] = exp((integrator.data.x[i] - A)/B) / B
        end

        return jacobian
    end

    function get_linear_grid_matching(integrator::GaussLegendreIntegrator, a::Number, b::Number)
        grid = zeros(Float64, length(integrator.data.x))

        for i = 1:length(integrator.data.x)
            grid[i] = ((b - a) * integrator.data.x[i] + a + b) / 2.0
        end

        return grid
    end

    function get_linear_jacobian_matching(integrator::GaussLegendreIntegrator, a::Number, b::Number)
        return (b - a) / 2.0 .+ zeros(Float64, length(integrator.data.x))
    end
end