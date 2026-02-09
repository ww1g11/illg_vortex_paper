using MicroMagnetic
using Printf
using CairoMakie

@using_gpu()
function init_fun(x, y, z)
    r = sqrt(x^2 + y^2)
    if r < 20e-9
        return (0, 0, -1)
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
   #save_vtk(sim, "vortex.vts")
   fig = plot_m(sim; figsize=(300, 300), arrows=(2, 2), colorrange=(-1,1), colormap=:lightrainbow)
   save(@sprintf("vortex1.png"), fig)
end

relax_system()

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
   
    run_sim(sim; steps=1000, dt=1e-12, save_m_every=1)
    ovf2movie(name*"_InertialLLG"; output=name*".mp4", component='z', figsize=(400, 400), arrows=(28, 28), colorrange=(-1,1));
    rm(name*"_InertialLLG", recursive=true)
    save_vtk(sim, name*"/m_1000.vts")
end


id = parse(Int, ARGS[1])
Hzs = [Hz for Hz = 1000:100:5000]
fws = 1:0.02:4
for Hz in Hzs[id:end], fw in fws
    apply_pulse(;fwhm=fw*1e-12, Hz=Hz)
end


#apply_pulse(;fwhm=3e-12, Hz=1000)