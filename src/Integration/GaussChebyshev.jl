module GaussChebyshev
    import ..Integrators
    
    ##################### Gauss Chebyshev #####################
    struct GaussChebyData
        x::Vector{Float64}
        w::Vector{Float64}

        GaussChebyData(N::Int) = begin
            narray = Float64.(1:N)

            a = pi / (N + 1.0)

            x = cos.(narray .* a)
            w = a .* (sin.(narray .* a)).^2

            return new(x, w)
        end
    end    

    struct GaussChebyIntegrator <: Integrators.Integrator
        data::GaussChebyData

        GaussChebyIntegrator(N::Int) = begin
            return new(GaussChebyData(N))
        end
    end

    # TODO check GC integrator
    function integrate(integrator::GaussChebyIntegrator, f::Function)
        res::Float64 = 0.0
        for i = 1:length(integrator.data.x)
            res += integrator.data.w[i] * f(integrator.data.x[i])
        end

        return res
    end

    function integrate_complex(integrator::GaussChebyIntegrator, f::Function)
        res::ComplexF64 = 0.0
        for i = 1:length(integrator.data.x)
            res += integrator.data.w[i] * f(integrator.data.x[i])
        end

        return res
    end


    ##################### Gauss Chebyshev, first kind #####################
    # ∫_{-1}^{1} f(x) / √(1 - x²) dx ≈ Σ w_k f(x_k),  x_k = cos((2k - 1)π / 2N),  w_k = π / N
    struct GaussChebyFirstKindData
        x::Vector{Float64}
        w::Vector{Float64}

        GaussChebyFirstKindData(N::Int) = begin
            x = [cos((2.0 * k - 1.0) * pi / (2.0 * N)) for k = 1:N]
            w = fill(pi / N, N)

            return new(x, w)
        end
    end

    struct GaussChebyFirstKindIntegrator <: Integrators.Integrator
        data::GaussChebyFirstKindData

        GaussChebyFirstKindIntegrator(N::Int) = begin
            return new(GaussChebyFirstKindData(N))
        end
    end

    function integrate(integrator::GaussChebyFirstKindIntegrator, f::Function)
        res = zero(ComplexF64)
        for k = 1:length(integrator.data.x)
            res += integrator.data.w[k] * f(integrator.data.x[k])
        end

        return res
    end

    function integrate_vector_entrywise(integrator::GaussChebyFirstKindIntegrator, f::Function)
        x = integrator.data.x
        w = integrator.data.w

        sum = w[1] * f(x[1])
        for k = 2:length(x)
            sum += w[k] * f(x[k])
        end

        return sum
    end

    function integrate_vector_entrywise!(out::AbstractArray{<:Number}, f_buffer::AbstractArray{<:Number}, integrator::GaussChebyFirstKindIntegrator, f::Function)
        x = integrator.data.x
        w = integrator.data.w

        fill!(out, zero(eltype(out)))
        for k = 1:length(x)
            f(f_buffer, x[k])   # f_buffer[i, a] = f(x_k) at each i, a
            out .+= w[k] .* f_buffer
        end

        return out
    end
end