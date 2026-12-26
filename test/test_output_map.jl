# Outputs that are not simply the denormalized network outputs: derived outputs whose terms
# carry model inputs, and outputs the network predicts per unit of an input.

@testset "derived outputs with input factors and per-input outputs" begin
    xnames = ["AS_2", "AS_3_log10", "ZS_3", "RLNS_1"]
    ynames = ["OUT_G_elec", "OUT_G_ion1", "OUT_G_ion2", "OUT_Q_elec"]
    chain = Flux.f64(Flux.Chain(Flux.Dense(4 => 8, tanh), Flux.Dense(8 => 3)))   # ion1 is not predicted
    base = Dict{Symbol,Any}(
        :fluxmodel => chain, :name => "output_map_test", :date => TurbulentTransport.Dates.now(),
        :xnames => xnames, :ynames => ynames,
        :xm => [0.9, -2.0, 30.0, 1.0], :xσ => [0.1, 0.5, 10.0, 2.0],
        :ym => [0.1, -0.2, 0.3], :yσ => [1.5, 0.7, 1.1],
        :xbounds => [-Inf Inf; -Inf Inf; -Inf Inf; -Inf Inf], :ybounds => zeros(3, 2),
        :yscale => [0.1, 1.0, 0.1], :vexb_convention => :tgyro)
    full = copy(base)
    full[:derived_outputs] = [Dict{String,Any}("name" => "OUT_G_ion1", "sources" => ["OUT_G_elec", "OUT_G_ion2"],
        "coefficients" => [1.0, -1.0], "factors" => [String[], ["ZS_3"]])]
    full[:output_divisors] = [Dict{String,Any}("name" => "OUT_G_ion2", "divisor" => "AS_3")]
    model = TurbulentTransport.dict2mod(full)
    @test model.nions == 2

    # raw inputs (AS_3 is fed raw; the model takes its log10 itself)
    x = [0.95 0.90 0.99; 1e-2 1e-4 3e-3; 25.0 40.0 46.0; 0.5 2.0 -1.0]
    net(xj) = begin
        z = chain((([xj[1], log10(xj[2]), xj[3], xj[4]]) .- full[:xm]) ./ full[:xσ])
        full[:yscale] .* sinh.(z .* full[:yσ] .+ full[:ym])
    end
    y = flux_array(model, x; warn_nn_train_bounds=false)
    @test size(y) == (4, 3)
    for j in 1:3
        n = net(x[:, j])
        @test y[1, j] ≈ n[1]
        @test y[3, j] ≈ n[2] * x[2, j]                       # per unit of AS_3
        @test y[2, j] ≈ n[1] - x[3, j] * n[2] * x[2, j]      # G_e - ZS_3 * G_ion2
        @test y[4, j] ≈ n[3]
        @test y[1, j] ≈ y[2, j] + x[3, j] * y[3, j]          # ambipolar by construction
        @test flux_array(model, x[:, j]; warn_nn_train_bounds=false) ≈ y[:, j]
    end

    # a per-input output without any derived one
    only_div = copy(base)
    only_div[:fluxmodel] = Flux.f64(Flux.Chain(Flux.Dense(4 => 8, tanh), Flux.Dense(8 => 4)))
    only_div[:ym] = [0.1, 0.0, -0.2, 0.3]; only_div[:yσ] = [1.5, 1.0, 0.7, 1.1]
    only_div[:yscale] = Float64[]; only_div[:ybounds] = zeros(4, 2)
    only_div[:output_divisors] = [Dict{String,Any}("name" => "OUT_G_ion2", "divisor" => "AS_3")]
    m2 = TurbulentTransport.dict2mod(only_div)
    z = only_div[:fluxmodel](([x[1, 1], log10(x[2, 1]), x[3, 1], x[4, 1]] .- base[:xm]) ./ base[:xσ]) .* only_div[:yσ] .+ only_div[:ym]
    y2 = flux_array(m2, x[:, 1]; warn_nn_train_bounds=false)
    @test y2 ≈ [z[1], z[2], z[3] * x[2, 1], z[4]]

    # both keys survive a save / load round trip
    d = TurbulentTransport.mod2dict(model)
    @test d[:derived_outputs] == full[:derived_outputs]
    @test d[:output_divisors] == full[:output_divisors]
    @test flux_array(TurbulentTransport.dict2mod(d), x; warn_nn_train_bounds=false) ≈ y

    # misuse is caught when the model is built
    bad = copy(full); bad[:output_divisors] = [Dict{String,Any}("name" => "OUT_G_ion2", "divisor" => "AS_9")]
    @test_throws ErrorException TurbulentTransport.dict2mod(bad)
    bad = copy(full); bad[:output_divisors] = [Dict{String,Any}("name" => "OUT_G_ion1", "divisor" => "AS_3")]
    @test_throws ErrorException TurbulentTransport.dict2mod(bad)
    @test_throws ErrorException flux_array(model, x; warn_nn_train_bounds=false, fidelity=:GKNN)
end

