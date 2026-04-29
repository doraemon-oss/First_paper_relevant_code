# ----------------------------------------------------------------------------------------
# 					SIMULATION PARAMETERS FOR THE PIC-CODE SMILEI
# ----------------------------------------------------------------------------------------
from numpy import linspace,sqrt,pi   #vstack
from numpy.random import randint

# --------------------------------
# MY PYTHON VARIABLES AND FUNCTION
# --------------------------------
Lx       = 60
Ly       = 60

rx1      = Lx/2-18.82  
rx2      = Lx/2+18.82 
ry       = Ly*0.5
rcoil    = 4.70

dx       = Lx/1664
dt       = 0.98*dx/sqrt(2)  # 0.04997

n0       = 1.0


# omega_ci = 38966.2*dt  # 2565.14
t_total  = 541587   #10838242
t_rise = 56415.33576   #1128977   #581*1024=5945944
#dt = 2.4

tout_max = 2048
tout_min = 4096
#rand_tk  = 1301  # Percentage of particles randomly selected for tracking

# --------------------------------------
# SMILEI's VARIABLES (DEFINED IN BLOCKS)
# --------------------------------------

Main(
    geometry               = "2Dcartesian",
    interpolation_order    = 2 ,
    grid_length            = [Lx, Ly],
    cell_length            = [dx, dx],
    number_of_patches      = [64, 64],
    timestep_over_CFL      = 0.98,
    number_of_timesteps    = 1210000,    #50%
    #simulation_time        = t_total*0.5,
    EM_boundary_conditions = [
        ['silver-muller'],
        ['silver-muller'],
    ],
    random_seed = smilei_mpi_rank,
    print_every = 2048
)


LoadBalancing(
    initial_balance = True,
    every = 500
)


def n1(x,y):
    if sqrt((x-rx1)**2+(y-ry)**2)<rcoil or sqrt((x-rx2)**2+(y-ry)**2)<rcoil: 
        return 0.
    else: 
        return n0
Species(
    name                    = "ele",
    position_initialization = 'random',
    momentum_initialization = 'maxwell-juettner',
    temperature             = [0.001],
    particles_per_cell      = 32,  # 64 --> 65122816
    mass                    = 1.0,
    charge                  = -1.0,
    number_density          = n1,
    boundary_conditions     = [
        ['remove'],
    ]
)


Species(
    name                    = "ion",
    position_initialization = 'random',
    momentum_initialization = 'maxwell-juettner',
    temperature             = [0.001],
    particles_per_cell      = 32,
    mass                    = 400.,
    charge                  = 1.0,
    number_density          = n1,
    boundary_conditions     = [
        ['remove'],
    ]
)


def j0space(x,y):
    if sqrt((x-rx1)**2+(y-ry)**2)<rcoil or sqrt((x-rx2)**2+(y-ry)**2)<rcoil: 
        return 1
    else: 
        return 0.
# def j0t(t):
#     if t<t_rise:
#         return 0.1511 * (t / t_rise)
#     else:
#         return 0.1511* np.exp(-(t - t_rise) / (t_total-t_rise))
Antenna(
    field         = "Jz",
    space_profile = j0space,
    time_profile  = tpolygonal(points=[0, t_rise, t_total], \
                               values=[0, 0.1511, 0.0556])
    #time_profile = j0t
)


# ----------------------------------------
# SMILEI's DIAGNOSTICS (DEFINED IN BLOCKS)
# ----------------------------------------
DiagScalar(
    every     = tout_max,
    vars      = ['Utot','Ukin','Uelm','Ukin_bnd','Uelm_bnd','Ukin_ele','Ntot_ele'],
    precision = 5
)

DiagFields(
    name         = 'snap',
    every        = tout_max,
    flush_every  = tout_max,
    #time_average = tout_max,
    fields       = ['Ex','Ey','Ez','Bx','By','Bz','Jx','Jy','Jz','Jx_ele','Jy_ele','Jz_ele','Jx_ion','Jy_ion','Jz_ion','Rho_ion','Rho_ele']
)

#1
DiagParticleBinning(
    name               = "spectrum",
    deposited_quantity = "weight",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["ekin", 0.0, 0.3, 3000, "edge_inclusive"]
    ]
)

# DiagParticleBinning(
#     name               = "spectrum2",
#     deposited_quantity = "weight",
#     every              = tout_min,
#     flush_every        = tout_min,
#     species            = ["ele"],
#     axes = [
#         ["x", 15., 45., 1],
#         ["ekin", 0., 0.45, 5000, "edge_inclusive"]
#     ]
# )
#2
DiagParticleBinning(
    name               = "ekin",
    deposited_quantity = "weight_ekin",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#3
DiagParticleBinning(
    name               = "ele_px",
    deposited_quantity = "weight_px",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#4
DiagParticleBinning(
    name               = "ele_py",
    deposited_quantity = "weight_py",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#5
DiagParticleBinning(
    name               = "ele_pz",
    deposited_quantity = "weight_pz",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#6
DiagParticleBinning(
    name               = "ion_px",
    deposited_quantity = "weight_px",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ion"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#7
DiagParticleBinning(
    name               = "ion_py",
    deposited_quantity = "weight_py",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ion"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#8
DiagParticleBinning(
    name               = "ion_pz",
    deposited_quantity = "weight_pz",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ion"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)

#9
DiagParticleBinning(
    name               = "ele_prexx",
    deposited_quantity = "weight_vx_px",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#10
DiagParticleBinning(
    name               = "ele_preyy",
    deposited_quantity = "weight_vy_py",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#11
DiagParticleBinning(
    name               = "ele_prezz",
    deposited_quantity = "weight_vz_pz",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#12
DiagParticleBinning(
    name               = "ele_prexy",
    deposited_quantity = "weight_vx_py",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#13
DiagParticleBinning(
    name               = "ele_preyz",
    deposited_quantity = "weight_vy_pz",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#14
DiagParticleBinning(
    name               = "ele_prexz",
    deposited_quantity = "weight_vx_pz",
    every              = tout_max,
    flush_every        = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)

##  avergae


DiagFields(
    name         = 'snap_ave',
    every        = tout_max,
    flush_every  = tout_max,
    time_average = tout_max,
    fields       = ['Ex','Ey','Ez','Bx','By','Bz','Jx','Jy','Jz','Jx_ele','Jy_ele','Jz_ele','Jx_ion','Jy_ion','Jz_ion','Rho_ion','Rho_ele']
)

##15
DiagParticleBinning(
    name               = "spectrum_ave",
    deposited_quantity = "weight",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["ekin", 0.0, 0.3, 3000, "edge_inclusive"]
    ]
)

##16
DiagParticleBinning(
    name               = "ekin_ave",
    deposited_quantity = "weight_ekin",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
##17
DiagParticleBinning(
    name               = "ele_px_ave",
    deposited_quantity = "weight_px",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
##18
DiagParticleBinning(
    name               = "ele_py_ave",
    deposited_quantity = "weight_py",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
##19
DiagParticleBinning(
    name               = "ele_pz_ave",
    deposited_quantity = "weight_pz",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)


##20
DiagParticleBinning(
    name               = "ion_px_ave",
    deposited_quantity = "weight_px",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ion"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
##21
DiagParticleBinning(
    name               = "ion_py_ave",
    deposited_quantity = "weight_py",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ion"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
##22
DiagParticleBinning(
    name               = "ion_pz_ave",
    deposited_quantity = "weight_pz",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ion"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)

##23
DiagParticleBinning(
    name               = "ele_prexx_ave",
    deposited_quantity = "weight_vx_px",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#24
DiagParticleBinning(
    name               = "ele_preyy_ave",
    deposited_quantity = "weight_vy_py",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#25
DiagParticleBinning(
    name               = "ele_prezz_ave",
    deposited_quantity = "weight_vz_pz",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
#26
DiagParticleBinning(
    name               = "ele_prexy_ave",
    deposited_quantity = "weight_vx_py",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
##27
DiagParticleBinning(
    name               = "ele_preyz_ave",
    deposited_quantity = "weight_vy_pz",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)
##28
DiagParticleBinning(
    name               = "ele_prexz_ave",
    deposited_quantity = "weight_vx_pz",
    every              = tout_max,
    flush_every        = tout_max,
    time_average       = tout_max,
    species            = ["ele"],
    axes               = [
        ["x", 0., Lx, 1665],
        ["y", 0., Ly, 1665]
    ]
)

# def track_filter(particles):
#     if Main.iteration == 0:
#         return particles.id == randint(0,rand_tk,size=len(particles.id),dtype='uint64')
#     else:
#         return particles.id > 0
# def my_filter(particles):
#     return (particles.x > 16.875) * (particles.x < 23.125) + (particles.y > 16.875)* (particles.x < 23.125)


# DiagTrackParticles(
#     species     = "ele",
#     every       = 64,
#     flush_every = tout_max,
#     filter      = my_filter,
#     attributes  = ["x","y","px","py","pz","w","Ex","Ey","Ez","Bx","By","Bz"]
# )

Checkpoints(
    #restart_dir = "dump1",
    dump_step = 20000,
    #dump_minutes = 2880.,
    exit_after_dump = False,
    keep_n_dumps = 1,
    # restart_dir    = '/public3/home/sc54759/yujiacheng/data_smilei/coil2d04',
    # restart_number = 1,
)

