k_crust = 2.5
T_surf = 740
T_solvus = 1500
t_crust = [30e3, 150e3, 350e3]
for t in t_crust:
    dtdz = (T_solvus - T_surf)/t
    print(f"Heat flux at {t/1000} km thickness: {dtdz*k_crust}")
