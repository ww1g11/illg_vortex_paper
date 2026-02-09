using CairoMakie
using MicroMagnetic

function calculate_sampling_parameters(nx::Int, ny::Int, arrows::Tuple{Int,Int})
    """
    Calculate sampling parameters with fractional start positions
    Ensures symmetry and uniform spacing
    """
    arrow_nx, arrow_ny = arrows
    
    function symmetric_sampling(n_total::Int, n_samples::Int)
        # Single point case - place at center
        if n_samples <= 1
            return (n_total + 1) / 2, 1.0, 1
        end

        step = n_total / n_samples
        start = step / 2 + 0.5
        return start, step, n_samples
    end
    
    function adaptive_sampling(n_total::Int, reference_step::Real)        
        # Calculate number of samples
        n_samples = max(1, round(Int, n_total / reference_step))
        step = n_total / n_samples
        start = 0.5 + step/2
        return start, step, n_samples
    end
    
    # Different sampling modes based on arrow configuration
    if arrows[1] < 0 && arrows[2] > 0
        # Mode 1: Fixed y samples, adaptive x
        start_y, step_y, arrow_ny = symmetric_sampling(ny, arrow_ny)
        start_x, step_x, arrow_nx = adaptive_sampling(nx, step_y)
        
    elseif arrows[1] > 0 && arrows[2] < 0
        # Mode 2: Fixed x samples, adaptive y
        start_x, step_x, arrow_nx = symmetric_sampling(nx, arrow_nx)
        start_y, step_y, arrow_ny = adaptive_sampling(ny, step_x)
        
    elseif arrows[1] < 0 && arrows[2] < 0
        # Mode 3: Both directions adaptive, same density
        max_arrows = 40
        _, step_size, _ = symmetric_sampling(max(nx, ny), max_arrows)
        start_x, step_x, arrow_nx = adaptive_sampling(nx, step_size)
        start_y, step_y, arrow_ny = adaptive_sampling(ny, step_size)
        
    else
        # Mode 4: Both directions fixed
        start_x, step_x, arrow_nx = symmetric_sampling(nx, arrow_nx)
        start_y, step_y, arrow_ny = symmetric_sampling(ny, arrow_ny)
    end
    
    return start_x, step_x, arrow_nx, start_y, step_y, arrow_ny
end

function bilinear_interpolation_grid(data::AbstractMatrix, x_coords, y_coords)
    nx, ny = size(data, 1), size(data, 2)
    new_nx = length(x_coords)
    new_ny = length(y_coords)
    result = zeros(new_nx, new_ny)
    
    for j in 1:new_nx
        x = x_coords[j]
        ix = clamp(floor(Int, x), 1, nx - 1)
        tx = x - ix
        
        for i in 1:new_ny
            y = y_coords[i]
            iy = clamp(floor(Int, y), 1, ny - 1)
            ty = y - iy

            bottom_val = data[ix, iy] * (1 - tx) + data[ix+1, iy] * tx
            top_val = data[ix, iy+1] * (1 - tx) + data[ix+1, iy+1] * tx
            result[j, i] = bottom_val * (1 - ty) + top_val * ty
        end
    end
    
    return result
end

function plot_m(spin; dx=1.0, dy=1.0, k=1, component='z', arrows=(-1, -1),
                              figsize=(500, -1), fig=nothing, ax=nothing, kwargs...)
    (_, nx, ny, nz) = size(spin)
    scale_factor = 10^floor(log10(dx))
    dx = dx / scale_factor
    dy = dy / scale_factor
    xs = [i * dx for i in 1:nx]
    ys = [j * dy for j in 1:ny]

    mx = spin[1, :, :, k]
    my = spin[2, :, :, k]
    mz = spin[3, :, :, k]
    lml = sqrt.(mx .^ 2 .+ my .^ 2 .+ mz .^ 2)
    mx[lml .< 0.1] .= NaN
    my[lml .< 0.1] .= NaN
    mz[lml .< 0.1] .= NaN

    size_x = figsize[1]
    size_y = figsize[2]
    if (size_y < 0)
        aspect_ratio = ny * dy / (nx * dx)
        size_y = Int(ceil(size_x * aspect_ratio))
    end

    show_arrow = true
    if arrows === nothing
        arrows = (-1, -1)
        show_arrow = false
    end

    start_x, step_x, arrow_nx, start_y, step_y, arrow_ny = calculate_sampling_parameters(nx, ny, arrows)

    I = start_x .+ (0:(arrow_nx - 1)) .* step_x
    J = start_y .+ (0:(arrow_ny - 1)) .* step_y

    Dx = dx * step_x
    Dy = dy * step_y

    if fig === nothing
        fig = Figure(; size=(size_x, size_y), backgroundcolor=:transparent)
    end

    if ax === nothing
        ax = Axis(fig[1, 1]; width=size_x, height=size_y, backgroundcolor=:transparent, spinewidth=0)
    end
    hidedecorations!(ax)

    if component == 'x'
        mm = mx
    elseif component == 'y'
        mm = my
    else
        mm = mz
    end

    valid_heatmap_args = [:alpha, :colormap, :colorrange, :interpolate, :colorscale,
                          :transparency]
    filtered_kwargs = Dict(kw => val for (kw, val) in kwargs if kw in valid_heatmap_args)

    heatmap!(ax, xs, ys, mm; filtered_kwargs...)

    if show_arrow
        lengthscale = 0.4 * sqrt(Dx^2 + Dy^2)
        mx_interp = bilinear_interpolation_grid(mx, I, J)
        my_interp = bilinear_interpolation_grid(my, I, J)
        arrows2d!(ax, I.*dx, J.*dy, mx_interp, my_interp; tipwidth=30, tiplength=40, shaftwidth=12, color=:gray36,
               lengthscale=lengthscale, align=:center)
    end
    return fig
end


for i = [1,2,3,4]
    m = read_vtk("$i.vts")
    spin = reshape(m, 3, 100, 100, 10)
    fig = plot_m(spin, figsize=(300, 300), arrows=(2, 2), colorrange=(-1,1), colormap=:lightrainbow, transparency=true)
    save("vortex_$i.png", fig)
end