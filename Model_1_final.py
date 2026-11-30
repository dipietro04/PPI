import numpy as np
import toolkit as tk
import matplotlib.pyplot as plt

M = 4.8685e24
R = 6051.8e3
MoI_f = 0.337
MoI_f_err = 0.024

rho_crust = 2900
rho_core = 11500
t_crust = [30e3, 1.5e5, 3.5e5]


def layer_thickness2(R, M, I, t_crust, rho_crust, rho_core):
    R_mantle = R - t_crust
    I_crust = 8/15*np.pi*(R**5 - R_mantle**5)*rho_crust
    M_crust = 4/3*np.pi*(R**3 - R_mantle**3)*rho_crust
    I_mantle = I - I_crust
    M_mantle = M - M_crust

    R_c0 = 4000
    rho_mantle, rho_c0 = tk.dens_prop(M_mantle, R_mantle, I_mantle, R_c0)
    R_c1 = 4100
    proceed = True
    while proceed:
        rho_mantle, rho_c1 = tk.dens_prop(M_mantle, R_mantle, I_mantle, R_c1)
        if abs(rho_c1 - rho_core) < 0.1:
            proceed = False
        else:
            R_cn = R_c1 - (R_c1 - R_c0)*(rho_c1 - rho_core)/(rho_c1 - rho_c0)
            R_c0 = R_c1
            R_c1 = R_cn
            rho_c0 = rho_c1

    R_core = R_c1

    return rho_mantle, R_core



I = M*R**2*(np.array([-MoI_f_err, 0, MoI_f_err]) + MoI_f)
l = len(t_crust)
R_core = np.zeros((3, l))
rho_mantle = np.zeros((3, l))

for i in range(3):
    for j in range(l):
        rho_mantle[i, j], R_core[i, j] = layer_thickness2(R, M, I[i], t_crust[j], rho_crust, rho_core)


for k in range(3):
    fig, ax = plt.subplots(1, 3)
    px = 1/plt.rcParams['figure.dpi']
    fig.set_figheight(600*px)
    fig.set_figwidth(1500*px)
    with open(f"Model_1_plots/Venus_MoI_{k}.txt", 'w') as file:
        for i in range(l):
            def venus_dens_homo(r):
                if r <= R_core[k, i]:
                    return rho_core
                elif r <= R - t_crust[i]:
                    return rho_mantle[k, i]
                else:
                    return rho_crust

            R_l, M_l, g_l, rho, I_l = tk.integrate_density(0, R, 100, venus_dens_homo)
            p_l = tk.integrate_pressure(R_l, M_l, g_l, venus_dens_homo)

            print(f"Mass error {M_l[-1]/M - 1}, MoI error {I_l[-1]/I[k] - 1}")

            ax[0].plot(R_l, rho)
            ax[1].plot(R_l, p_l)
            ax[2].plot(R_l, g_l)

            file.write(f"{t_crust[i]} {R_core[k, i]} {rho_mantle[k, i]}\n")

    ax[0].legend([str(t_crust[i]/1000) + " km" for i in range(l)])

    for i in range(3):
        ax[i].set_xlabel("Radius [m]")

    ax[0].set_ylabel("Density [kg/m3]")
    ax[1].set_ylabel("Pressure [Pa]")
    ax[2].set_ylabel("Gravitational acceleration [m/s2]")
    fig.suptitle(f"Homogeneous layer model: {['Low', 'Medium', 'High'][k]} Moment of Inertia")
    plt.tight_layout()
    fig.savefig(f"Model_1_plots/MoI_{k}.png")
    plt.show()


