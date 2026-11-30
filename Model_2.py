import numpy as np
import matplotlib.pyplot as plt
import toolkit as tk
import time

T_core_range = [3500, 5100, 6750]

fig, ax = plt.subplots(2,2)

crust_style = ["dotted", "dashed", "solid"]
temp_color = ["green", "blue", "red"]

for crust_ind in range(3):

    k = 1
    with open(f"Model_1_plots/Venus_MoI_{k}.txt") as file:
        lines = file.readlines()

    data = lines[crust_ind].split(" ")

    R_core_model1 = float(data[1])
    t_crust = float(data[0])
    rho_mantle_model1 = float(data[2])
    rho_core_model1 = 11.5e3

    #number of iron atoms per olivine "molecule" (0 - 2)
    ol_Fe_range = [1, 1, 1]




    for T_iter in range(len(T_core_range)):
        T_core = T_core_range[T_iter]
        #planet
        M = 4.8685e24
        R = 6051.8e3
        MoI_f = 0.337
        G = 6.6743e-11

        #structure

        #surface
        T_surf = 740
        p_surf = 92e5

        #crust (basalt)
        rho_crust0 = 2900
        Cp_crust = 1000
        k_crust = 2.5
        T_solvus = 1500
        bulk_mod_crust = 30e9
        visc_crust = 1e21
        cte_crust = 6e-6

        ol_Fe = ol_Fe_range[T_iter]
        m_olivine = 16*4 + 28.1 + 55.8*ol_Fe + 24.3*(2 - ol_Fe) #molar
        m_olivine_Fe = 16*4 + 28.1 + 55.8*2
        m_olivine_Mg = 16*4 + 28.1 + 24.3*2

        #mantle (olivine)
        cte_mantle = 2.5e-5
        Cp_mantle = 1100
        bulk_mod_mantle = 130e9
        rho_mantle0 = (ol_Fe*m_olivine_Fe + (2 - ol_Fe)*m_olivine_Mg)/(ol_Fe*m_olivine_Fe/4300 + (2 - ol_Fe)*m_olivine_Mg/3300)
        visc_mantle = 1e20
        k_mantle = 3

        #core (iron)
        cte_core = 1.2e-5
        visc_core = 1e15
        k_core = 79
        Cp_core = 450
        rho_core0 = 7874
        bulk_mod_core = 170e9

        crust_diffusivity = k_crust/(Cp_crust*rho_crust0)
        mantle_diffusivity = k_mantle/(Cp_mantle*rho_mantle_model1)
        core_diffusivity = k_core/(Cp_core*rho_core_model1)

        g_crust = G*M/R**2
        g_mantle = G*4/3*np.pi*(R_core_model1**3*(rho_core_model1 - rho_mantle_model1) + (R - t_crust + R_core_model1)**3/8*rho_mantle_model1)/(R - t_crust + R_core_model1)**2*4
        g_core = G*4/3*np.pi*R_core_model1/2*rho_core_model1

        Ra_crust = rho_crust0*g_crust*t_crust**3*cte_crust*(T_solvus - T_surf)/(visc_crust*crust_diffusivity)
        Ra_mantle = rho_mantle_model1*g_mantle*(R - R_core_model1 - t_crust)**3*cte_mantle*(T_core - T_solvus)/(visc_mantle*mantle_diffusivity)
        Ra_core = rho_core_model1*g_mantle*R_core_model1**3*cte_core*(T_core*0.1)/(visc_core*core_diffusivity)

        print(f"Crust thicknes {t_crust}, core tempertature {T_core}")
        print("Rayleigh numbers:")
        print(Ra_crust, Ra_mantle, Ra_core)


        def rho(rho0, delta_p, T, cte, bulk_modulus):
            return rho0*(1 - cte*T + delta_p/bulk_modulus)


        def rho_iron(rho0, delta_p, T, cte):
            u = delta_p/159.3e9
            rho = rho0*((1 + u/0.135032 + 6.15202*u**2 + 0.142236*u**3) ** 0.135032 - cte*T)
            return rho


        def rho_olivine(rho0, delta_p, T, cte):
            u = delta_p/126.3e9
            rho = rho0*((1 + u/0.176626 + 4.11617*u**2 + 0.200623*u**3) ** 0.176626 - cte*T)
            return rho


        dtdz_crust = (T_solvus - T_surf)/t_crust
        q_flux = dtdz_crust*k_crust


        mantle_adiabat = cte_mantle*g_mantle*T_solvus/Cp_mantle
        core_adiabat = cte_core*g_core*T_core/Cp_core

        iterate_structure = True
        initial_run = True

        R_core_prev = R_core_model1
        R_core_next = R_core_prev

        while iterate_structure:
            #print(f"New radius: {R_core_next}")
            def temp(r):
                if r < R_core_next:
                    return T_core - r*core_adiabat
                elif r < R - t_crust:
                    return T_solvus + (R - t_crust - r)*mantle_adiabat
                else:
                    return T_solvus + (T_surf - T_solvus)*(r - R + t_crust)/t_crust

            def dens0(r):
                if r <= R_core_next:
                    return rho_core_model1
                elif r <= R - t_crust:
                    return rho_mantle_model1
                else:
                    return rho_crust0

            r_plot = np.linspace(0, R, 1001)
            dR = 10000
            R0 = np.arange(0, R + dR, dR)

            rho0 = np.zeros(len(R0))
            proceed = True
            iter_count = 0
            p0 = np.zeros(len(R0))

            tol_rho = 10
            tol_p = 1e6
            coarse_tol = 0
            while proceed:
                R0, M0, g0, rho1, I0 = tk.integrate_density(0, R, dR, dens0)
                p1 = tk.integrate_pressure(R0, M0, g0, dens0)
                end_int = time.perf_counter()

                def dens0(r):
                    if r < R_core_next:
                        return rho_iron(rho_core0, np.interp(r, R0, p1) - 1e5, temp(r), cte_core)
                    elif r < R - t_crust:
                        return rho_iron(rho_mantle0, np.interp(r, R0, p1) - 1e5, temp(r), cte_mantle)
                    else:
                        return rho(rho_crust0, np.interp(r, R0, p1) - 1e5, temp(r), cte_crust, bulk_mod_crust)

                if max(abs(rho0 - rho1)) < tol_rho and max(abs(p0 - p1)) < tol_p:
                    if coarse_tol < 4:
                        tol_rho /= 3.15
                        tol_p /= 3.15
                        dR /= 3.15
                        Rn = np.arange(0, R + dR, dR)
                        p1 = np.interp(Rn, R0, p1)
                        rho0 = np.interp(Rn, R0, rho1)
                        p0 = p1
                        R0 = Rn
                        coarse_tol += 1
                        print(f"switching to fine tolerance {coarse_tol}")
                    else:
                        proceed = False
                else:
                    rho0 = rho1
                    p0 = p1
                    iter_count += 1
                    print(f"Consistency iteration {iter_count}")

            if initial_run: #save data for next iteration
                M_prev = M0[-1]
                R_core_next = R_core_prev*1.1
                initial_run = False
            else:
                M_next = M0[-1] #just calculated
                if abs(M_next - M)/M < 1e-5 or abs(R_core_next - R_core_prev) < 100:
                    iterate_structure = False
                    #print(f"Mass error {abs(M_next - M)/M}")
                else:
                    #print(f"Mass error {abs(M_next - M)/M}")
                    #print(R_core_prev, R_core_next, M_prev, M_next)
                    R_core_new = R_core_next - (R_core_next - R_core_prev)*(M_next - M)/(M_next - M_prev)
                    M_prev = M_next #move data
                    R_core_prev = R_core_next
                    R_core_next = R_core_new

        print(f"Core radius: {R_core_next}")
        print(f"Mass: {M0[-1]}")
        print(f"MoI factor: {I0[-1]/(M0[-1]*R**2)}")


        ax[0,0].plot(r_plot, [temp(r) for r in r_plot], color=temp_color[T_iter], linestyle=crust_style[crust_ind])
        ax[0,1].plot(R0, rho0, color=temp_color[T_iter], linestyle=crust_style[crust_ind])
        ax[1,0].plot(R0, p0, color=temp_color[T_iter], linestyle=crust_style[crust_ind])
        ax[1,1].plot(R0, g0, color=temp_color[T_iter], linestyle=crust_style[crust_ind])

        fig.suptitle(f"Venus interior profile")
        ax[0,0].set_xlabel("Radius from center [m]")
        ax[0,1].set_xlabel("Radius from center [m]")
        ax[1,0].set_xlabel("Radius from center [m]")
        ax[1,1].set_xlabel("Radius from center [m]")

        ax[0,0].set_ylabel("Temperature [K]")
        ax[0,1].set_ylabel("Density [kg/m3]")
        ax[1,0].set_ylabel("Pressure [Pa]")
        ax[1,1].set_ylabel("Gravitational acceleration [m/s2]")

        Rx, M_core, gx, rhox, Ix = tk.integrate_density(0, R_core_next, 100, dens0)
        Rx, M_crust, gx, rhox, Ix = tk.integrate_density(0, R - t_crust, 100, dens0)

        M_core = M_core[-1]
        M_crust = M_crust[-1] - M_core



        n_Fe = M_core/55.8 + M_crust/m_olivine*ol_Fe
        n_O = M_crust/m_olivine*4
        n_si = M_crust/m_olivine
        n_Mg = M_crust/m_olivine*(2 - ol_Fe)

        n_tot = n_Fe + n_O + n_si + n_Mg

        print(f"Oxygen: {n_O/n_tot}")
        print(f"Iron: {n_Fe/n_tot}")
        print(f"silicon: {n_si/n_tot}")
        print(f"Magnesium: {n_Mg/n_tot}")

ax_leg = []
for T_core in T_core_range:
    ax_leg.append(f"Core temperature {T_core} K")
ax[0,0].legend(ax_leg)
plt.tight_layout()
plt.show()

