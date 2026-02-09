using MicroMagnetic
using Printf
using CairoMakie

include("plot_vortex.jl")

@using_gpu()
function init_fun(x, y, z)
    r = sqrt(x^2 + y^2)
    if r < 20e-9
        return (0, 0, 1)
    end
    return (-y / r, x / r, 0)
end

function circular_Ms(x, y, z)
    if x^2 + y^2 <=100^2*1e-18
        return 0.92/mu_0
    end
    return 0
end

function relax_system()
   mesh = FDMesh(; nx=100, ny=100, nz=10, dx=2e-9, dy=2e-9, dz=2e-9);
   sim = Sim(mesh; driver="SD", name="vortex")

   set_Ms(sim, circular_Ms) 
   add_exch(sim, 1.3e-11) 
   add_demag(sim)

   init_m0(sim, init_fun)
   #init_m0(sim, read_vtk("vortex.vts"))
   relax(sim; stopping_dmdt=0.001)
   save_vtk(sim, "vortex.vts")
   fig = plot_m(sim; figsize=(300, 300), arrows=(20, 20), colorrange=(-1,1), colormap=:lightrainbow)
   save(@sprintf("vortex1.png"), fig)
end

#relax_system()

function calculate_Lz(spin::Array{Float64, 4}, dx::Float64, dy::Float64)
    nx, ny = size(spin, 2), size(spin, 3)
    
    x0 = (nx - 1) * dx / 2
    y0 = (ny - 1) * dy / 2    
    Lz = 0.0
    
    for j in 1:ny
        y = (j - 1) * dy - y0  # 相对于中心的y坐标
        for i in 1:nx
            x = (i - 1) * dx - x0  # 相对于中心的x坐标
            
            mx = spin[1, i, j, 1]
            my = spin[2, i, j, 1]
            
            Lz += x * my - y * mx
        end
    end
    
    return Lz * dx * dy
end

function skyrmion_number(sim)
    m = Array(sim.spin)
    mesh = sim.mesh
    Q = compute_skyrmion_number(m, mesh)/10
    m = reshape(m, (3, mesh.nx, mesh.ny, mesh.nz))
    C = calculate_Lz(m, mesh.dx*1e9, mesh.dy*1e9)
    return Q, C
end

function apply_pulse(;fwhm=1e-12, Hz=100)
    name = @sprintf("Hz_%gmT_FW_%g", Hz, fwhm*1e12)

    if isdir(name)
        return 
    end
    mkdir(name)

    mesh = FDMesh(; nx=100, ny=100, nz=10, dx=2e-9, dy=2e-9, dz=2e-9);

    sim = Sim(mesh; driver="InertialLLG", name=name)
    sim.driver.alpha = 0.023
    sim.driver.tau = 11.3e-12
    sim.driver.gamma = 2.21e5

    set_Ms(sim, circular_Ms) 
    add_exch(sim, 1.3e-11) 
    add_demag(sim)

    function gaussian_pulse(t)
        t0 = 5e-12
        sigma = fwhm / (2 * sqrt(2 * log(2)))  
        return exp(-(t - t0)^2 / (2 * sigma^2))
    end

    add_zeeman(sim, (0, 0, Hz*mT), gaussian_pulse)

    init_m0(sim, read_vtk("vortex.vts"))
   
    #run_sim(sim; steps=1500, dt=1e-12, save_m_every=1, saver_item=SaverItem(("Q", "C"), ("<>", "<>"), skyrmion_number))
    #ovf2movie(name*"_InertialLLG"; output=name*".mp4", component='z', figsize=(300, 300), arrows=(20, 20), colorrange=(-1,1), framerate=24, colormap=:lightrainbow);
    #rm(name*"_InertialLLG", recursive=true)
    #save_vtk(sim, name*"/m_1500.vts")

    for i = 0:1000
        ovf = read_ovf(@sprintf("%s_InertialLLG/m_%08d.ovf", name, i))
        spin = reshape(ovf.data, 3, 100, 100, 10)
        fig = plot_m(spin, figsize=(300, 300), arrows=(12, 12), colorrange=(-1,1), colormap=:lightrainbow, transparency=true)
        save(@sprintf("%s/m_%d.png", name, i), fig)
    end

end


id = parse(Int, ARGS[1])
all = [(4000, 2.1), (4000, 2.7), (4000, 3.4)]
for (Hz, fw) in all
    apply_pulse(;fwhm=fw*1e-12, Hz=Hz)
end

#apply_pulse(;fwhm=3e-12, Hz=1000)