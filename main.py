import toolkit as tc
import numpy as np
import matplotlib.pyplot as plt

G = 6.6743e-11

M = 4.8685e24
R = 6051.8e3
MoI_f = 0.336
rho_b = np.linspace(2900, 4200, 100)

l = len(rho_b)
R_c = np.zeros(l)
rho_c = np.zeros(l)

for i in range(l):
    R_c[i], rho_c[i] = tc.core_prop(M, R, MoI_f, rho_b[i])


fig, ax = plt.subplots(2, 1)
ax[0].plot(rho_b, R_c)
ax[1].plot(rho_b, rho_c)

rho_b = 2900
R_c, rho_c = tc.core_prop(M, R, MoI_f, rho_b)
E = 80e9


g = G*M/((R + R_c)/2)**2
p_mantle = rho_b*g*(R - R_c)/2
eps = p_mantle/E
rho_compr = rho_b/(1 - eps)

R_c, rho_c = tc.core_prop(M, R, MoI_f, rho_compr)


print(rho_compr)
print(R_c, rho_c)

print(tc.core_prop(M, R, MoI_f, rho_b))
R_c, rho_c = tc.compress_outer_layer(M, R, MoI_f*M*R**2, 3000, E, 10)
print(R_c, rho_c)

plt.show()
