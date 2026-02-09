using MicroMagnetic
using Printf
using CairoMakie

function circular_Ms(x, y, z)
    if x^2 + y^2 <=100^2*1e-18
        return 0.92/mu_0
    end
    return 0
end

function calculate_Lz(spin::Array{Float64, 4}, dx::Float64, dy::Float64)
    nx, ny = size(spin, 2), size(spin, 3)
    
    x0 = (nx - 1) * dx / 2
    y0 = (ny - 1) * dy / 2    
    Lz = 0.0
    
    for j in 1:ny
        y = (j - 1) * dy - y0 
        for i in 1:nx
            x = (i - 1) * dx - x0
            
            mx = spin[1, i, j, 1]
            my = spin[2, i, j, 1]
            
            Lz += x * my - y * mx
        end
    end
    
    return Lz * dx * dy
end

function skyrmion_number(sim, Hz, fw)
    m = Array(sim.spin)
    mesh = sim.mesh
    Q = compute_skyrmion_number(m, mesh)/10
    m = reshape(m, (3, mesh.nx, mesh.ny, mesh.nz))
    c = calculate_Lz(m, mesh.dx*1e9, mesh.dy*1e9) / 2.095767522635e+06
    
    if Q < -0.3 && c > 0.8
        return 1
    elseif Q > 0.3 && c > 0.8
        return 2
    elseif Q < -0.3 && c < -0.8
        return 3
    elseif Q > 0.3 && c < -0.8
        return 4
    else
        println("error:", Hz, "  ",fw, " C=", c, "  Q=", Q)
        return 0
    end
end

mesh = FDMesh(; nx=100, ny=100, nz=10, dx=2e-9, dy=2e-9, dz=2e-9);
sim = Sim(mesh; driver="SD", name="SD")
set_Ms(sim, circular_Ms)

Hzs = [Hz for Hz = 1000:100:5000]
fws = 1:0.02:4
types = zeros(length(Hzs), length(fws))
Ps = zeros(length(Hzs), length(fws))
Cs = zeros(length(Hzs), length(fws))
 
for i in 1:length(Hzs), j in 1:length(fws)
    Hz = Hzs[i]
    fw = fws[j]
    name = @sprintf("data/Hz_%gmT_FW_%g/m_1000.vts", Hz, fw)
   
    init_m0(sim, read_vtk(name))
    types[i, j] = skyrmion_number(sim, Hz, fw)

    if types[i, j] == 0
        name = @sprintf("Hz_%gmT_FW_%g_2/m_1500.vts", Hz, fw)
   
        init_m0(sim, read_vtk(name))
        types[i, j] = skyrmion_number(sim, Hz, fw)
    end

    #Ps[i,j] = Q == 1
    #Cs[i,j] = c == 1
end

using NPZ
npzwrite("data.npy", types)