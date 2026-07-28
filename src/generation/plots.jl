import RecipesBase: @recipe

@recipe function plot(wf::GWTimeSeries)
    label --> ["h₊", "hₓ"]
    xguide --> "Time (s)"
    yguide --> "Strain"
    t = (0:(length(wf.h₊) - 1)) .* wf.δt
    (t, [wf.h₊ wf.hₓ])
end

@recipe function plot(wf::GWFrequencySeries)
    label --> ["|h̃₊|", "|h̃ₓ|"]
    xscale --> :log10
    yscale --> :log10
    xguide --> "Frequency (Hz)"
    yguide --> "Strain / Hz"
    f = (0:(length(wf.h̃₊) - 1)) .* wf.δf
    (f[2:end], [abs.(wf.h̃₊[2:end]) abs.(wf.h̃ₓ[2:end])])
end
