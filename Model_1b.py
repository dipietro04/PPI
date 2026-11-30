import numpy as np
import toolkit as tk
import matplotlib.pyplot as plt

M = 4.8685e24
R = 6051.8e3
MoI_f = 0.337 + 0.024

I = MoI_f*M*R**2

rho_crust = 2900
rho_core = 11500


def layer_thickness(R, M, I, t_crust, rho_crust, rho_core):
    R_r = R - t_crust
    I_crust = 8/15*np.pi*(R**5 - R_r**5)*rho_crust
    M_crust = 4/3*np.pi*(R**3 - R_r**3)*rho_crust
    I_r = I - I_crust
    M_r = M - M_crust
    MoI_fr = I_r/(M_r*R_r**2)

    rho_mantle0 = 4200
    R_c, rho_c0 = tk.core_prop(M_r, R_r, MoI_fr, rho_mantle0)
    rho_mantle1 = 4300
    proceed = True
    while proceed:
        R_c, rho_c1 = tk.core_prop(M_r, R_r, MoI_fr, rho_mantle1)
        print(rho_c1)
        if abs(rho_c1 - rho_core) < 0.1:
            proceed = False
        else:
            rho_mantlen = rho_mantle1 - (rho_mantle1 - rho_mantle0)*(rho_c1 - rho_core)/(rho_c1 - rho_c0)
            rho_mantle0 = rho_mantle1
            rho_mantle1 = rho_mantlen
            rho_c0 = rho_c1

    R_core = R_c
    rho_mantle = rho_mantle1

    return rho_mantle, R_core


def layer_thickness2(R, M, I, t_crust, rho_crust, rho_core):
    R_r = R - t_crust
    I_crust = 8/15*np.pi*(R**5 - R_r**5)*rho_crust
    M_crust = 4/3*np.pi*(R**3 - R_r**3)*rho_crust
    I_r = I - I_crust
    M_r = M - M_crust
    MoI_fr = I_r/(M_r*R_r**2)

    R_c0 = 5000
    rho_mantle, rho_c0 = tk.dens_prop(M_r, R_r, I_r, R_c0)
    R_c1 = 5100
    proceed = True
    while proceed:
        rho_mantle, rho_c1 = tk.dens_prop(M_r, R_r, I_r, R_c1)
        #print(rho_c1)
        if abs(rho_c1 - rho_core) < 0.1:
            proceed = False
        else:
            R_cn = R_c1 - (R_c1 - R_c0)*(rho_c1 - rho_core)/(rho_c1 - rho_c0)
            R_c0 = R_c1
            R_c1 = R_cn
            rho_c0 = rho_c1

    R_core = R_c1

    return rho_mantle, R_core


t_crust = np.array([20000, 50000, 1e5, 2e5, 5e5, 7e5, 1e6, 1.1e6])[0:6]
n = len(t_crust)
R_core = np.zeros(n)
rho_mantle = np.zeros(n)

for i in range(n):
    rho_mantle[i], R_core[i] = layer_thickness2(R, M, I, t_crust[i], rho_crust, rho_core)

fig, ax = plt.subplots(2, 1)
for i in range(n):
    def venus_dens_homo(r):
        if r <= R_core[i]:
            return rho_core
        elif r <= R - t_crust[i]:
            return rho_mantle[i]
        else:
            return rho_crust

    R_l, M_l, g_l, rho, I = tk.integrate_density(0, R, 100, venus_dens_homo)
    p_l = tk.integrate_pressure(R_l, M_l, g_l, venus_dens_homo)

    ax[0].plot(R_l, rho)
    ax[1].plot(R_l, p_l)
    #ax[2].plot(R_l, g_l)

ax[0].legend([str(t_crust[i]) for i in range(n)])
for i in range(2):
    ax[i].set_xlabel("Radius [m]")
ax[0].set_ylabel("Density [kg/m3]")
ax[1].set_ylabel("Pressure [Pa]")
#ax[2].set_ylabel("Gravity [m/s2]")
plt.tight_layout()

for i in range(n):
    print(t_crust[i], R_core[i], rho_mantle[i])

plt.show()
