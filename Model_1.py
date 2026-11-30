import numpy as np
import toolkit as tk
import matplotlib.pyplot as plt

M = 4.8685e24
R = 6051.8e3
MoI_f = 0.336

I = MoI_f*M*R**2

rho_crust = 2900

t_crust = 1200000
rho_mantle = 4000

R_r = R - t_crust
M_r = M - 4/3*np.pi*(R**3 - R_r**3)*rho_crust
I_r = I - 8/15*np.pi*(R**5 - R_r**5)*rho_crust
MoI_fr = I_r/(M_r*R_r**2)

R_c, rho_core = tk.core_prop(M_r, R_r, MoI_fr, rho_mantle)


def venus_dens_homo(r):
    if r <= R_c:
        return rho_core
    elif r <= R_r:
        return rho_mantle
    else:
        return rho_crust


R_l, M_l, g_l, rho = tk.integrate_density(0, R, 100, venus_dens_homo)
p_l = tk.integrate_pressure(R_l, M_l, g_l, venus_dens_homo)

fig, ax = plt.subplots(2,1)

ax[0].plot(R_l, rho)
ax[1].plot(R_l, p_l)

plt.show()
