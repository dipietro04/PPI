import numpy as np
import time
import density_profile as d

G = 6.6743e-11


def integrate_density(Rin: float, Rout: float, dR: float, dens_func):
    R = np.arange(Rin, Rout + dR, dR)
    l = len(R)
    M = np.zeros(l)
    g = np.zeros(l)
    rho = np.zeros(l)
    I = np.zeros(l)
    rho[0] = dens_func(R[0])
    for i in range(1, l):
        rho[i] = dens_func(R[i])
        M[i] = M[i - 1] + dR*4*np.pi*rho[i]*R[i]**2
        g[i] = G*M[i]/R[i]**2
        I[i] = I[i - 1] + dR*8*np.pi*rho[i]*R[i]**4/3
    return R, M, g, rho, I


def integrate_pressure(R :np.ndarray, M: np.ndarray, g: np.ndarray, dens_func):
    l = len(R)
    p = np.zeros(l)
    for i in range(l - 1, 0, -1):
        p[i - 1] = p[i] + dens_func(R[i])*g[i]*(R[i] - R[i - 1])
    return p


def layers(R: np.ndarray, rho: np.ndarray):
    M = 4/3*np.pi*sum(rho*(R**3 - np.concatenate([[0], R[:-1]])**3))
    I = 8/15*np.pi*sum(rho*(R**5 - np.concatenate([[0], R[:-1]])**5))
    MoI_f = I/(M*R[-1]**2)
    return M, I, MoI_f


def core_prop(M: float, R: float, MoI_f: float, rho_mantle: float):
    I = MoI_f*M*R**2
    R_c = np.sqrt((15*I/(8*np.pi) - rho_mantle*R**5)/(3*M/(4*np.pi) - rho_mantle*R**3))
    rho_c = (3*M/(4*np.pi) - rho_mantle*R**3)/R_c**3 + rho_mantle
    if R_c > R:
        print("Core too large")
    return R_c, rho_c


def dens_prop(M, R, I, R_c):
    A = np.array([[R**3, R_c**3], [R**5, R_c**5]])
    b = np.array([3*M/(4*np.pi), 15*I/(8*np.pi)])
    x = np.linalg.solve(A, b)
    return x[0], x[1] + x[0]


def compress_outer_layer(M, R, I, rho_0, E, dr):
    r = R
    m = M
    p = 0
    proceed = True
    I_crust = 0
    while proceed and r > 0:
        g = G*m/r**2
        rho = rho_0/(1 - p/E)
        m -= 4*np.pi*r**2*dr*rho
        p += rho*g*dr
        I_crust += (8/3)*np.pi*r**4*dr*rho
        I_c = I - I_crust

        I_c2 = 0.4*m*r**2
        if abs(I_c/I_c2 - 1) < 0.01 and r < 0.8*R:
            proceed = False
        else:
            r -= dr

    rho_c = m/(4/3*np.pi*r**3)
    return r, rho_c


if __name__ == "__main__":
    M_ref = 5.14523e24
    g_ref = 8.46
    R_ref = 6371e3
    def const_dens(r):
        return M_ref/(4/3*np.pi*R_ref**3)


    for dR in [1, 10, 100, 1000, 10000, 100000]:
        start = time.perf_counter()
        R, M, g, rho, I = integrate_density(0, R_ref, float(dR), const_dens)
        p = integrate_pressure(R, M, g, const_dens)
        stop = time.perf_counter()
        print(f"dR = {dR}: Time {stop - start} s, mass error {abs(M[-1]/M_ref - 1)}, gravity error {abs(g[-1]/g_ref - 1)}")

