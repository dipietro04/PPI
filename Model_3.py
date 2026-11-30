from burnman import Composition
from burnman.tools.chemistry import formula_mass
import numpy as np
import matplotlib.pyplot as plt
import burnman
from burnman import Mineral, PerplexMaterial, Composite, Layer, Planet
from burnman import minerals

venus_radius = 6051.8e3


t_crust = 350e3
core_radius = 2.9e6
T_top_core = 4850

core_composition = Composition({'Fe': 100}, 'weight')

lab_radius = venus_radius - t_crust
lab_temperature = 1500

for c in [core_composition]:
    c.renormalize('atomic', 'total', 1.)

core_elemental_composition = dict(core_composition.atomic_composition)
core_molar_mass = formula_mass(core_elemental_composition)

core = Layer('core', radii=np.linspace(0, core_radius, 21))

liq_iron = minerals.SE_2015.liquid_iron()
params = liq_iron.params

params['name'] = 'modified liquid iron'
params['formula'] = core_elemental_composition
params['molar_mass'] = core_molar_mass
delta_V = -2.3e-7
core_material = Mineral(params=params,
                              property_modifiers=[['linear',
                                                   {'delta_E': 0.,
                                                    'delta_S': 0.,
                                                    'delta_V': delta_V}]])

# check that the new inner core material does what we expect:
liq_iron.set_state(200.e9, 4000.)
core_material.set_state(200.e9, 4000.)
assert np.abs(delta_V - (core_material.V - liq_iron.V)) < 1.e-12

core.set_material(core_material)
core.set_temperature_mode('adiabatic', temperature_top=T_top_core)


olivine = minerals.SLB_2011.mg_fe_olivine(molar_fractions=[0.5, 0.5])

convecting_mantle_radii = np.linspace(core_radius, lab_radius, 101)
convecting_mantle = Layer('convecting mantle', radii=convecting_mantle_radii)

convecting_mantle.set_material(olivine)


convecting_mantle.set_temperature_mode('adiabatic')

surface_temperature = 740.


plg = minerals.SLB_2011.plagioclase()
cpx = minerals.SLB_2011.clinopyroxene()

plg.set_composition([0.6, 0.4])             # e.g. [anorthite, albite]
cpx.set_composition([0.6, 0.1, 0.1, 0.1, 0.1])  # must sum to 1, one value per endmember

basalt_crust = Composite([plg, cpx], [0.5, 0.5])  # molar fractions by default

basalt_crust.set_state(0.5e9, 700.)  # pressure in Pa, temperature in K
print(f"Density: {basalt_crust.density}")

#basalt_crust = minerals.SLB_2011.plagioclase(molar_fractions=[0.4, 0.6])
crust = Layer('crust', radii=np.linspace(lab_radius, venus_radius, 11))
crust.set_material(basalt_crust)
crust.set_temperature_mode('user-defined',
                           np.linspace(lab_temperature,
                                       surface_temperature, 11))

planet_venus = Planet('Venus',
                    [core,
                     convecting_mantle,
                     crust], verbose=True)
planet_venus.make()

print(f'mass = {planet_venus.mass:.3e}')
print(f'moment of inertia factor= {planet_venus.moment_of_inertia_factor:.4f}')

print('Layer mass fractions:')
for layer in planet_venus.layers:
    print(f'{layer.name}: {layer.mass / planet_venus.mass:.3f}')


fig = plt.figure(figsize=(8, 5))
ax = [fig.add_subplot(2, 2, i) for i in range(1, 5)]

bounds = np.array([[layer.radii[0]/1.e3, layer.radii[-1]/1.e3]
                   for layer in planet_venus.layers])
maxy = [15, 400, 12, 7000]
for bound in bounds:
    for i in range(4):
        ax[i].fill_betweenx([0., maxy[i]],
                            [bound[0], bound[0]],
                            [bound[1], bound[1]], alpha=0.2)

ax[0].plot(planet_venus.radii / 1.e3, planet_venus.density / 1.e3,
           label=planet_venus.name)
#ax[0].plot(premradii / 1.e3, premdensity / 1.e3, linestyle=':', label='PREM')
ax[0].set_ylabel('Density ($10^3$ kg/m$^3$)')
ax[0].legend()

# Make a subplot showing the calculated pressure profile
ax[1].plot(planet_venus.radii / 1.e3, planet_venus.pressure / 1.e9)
#ax[1].plot(premradii / 1.e3, prempressure / 1.e9, linestyle=':')
ax[1].set_ylabel('Pressure (GPa)')

# Make a subplot showing the calculated gravity profile
ax[2].plot(planet_venus.radii / 1.e3, planet_venus.gravity)
#ax[2].plot(premradii / 1.e3, premgravity, linestyle=':')
ax[2].set_ylabel('Gravity (m/s$^2)$')
ax[2].set_xlabel('Radius (km)')

# Make a subplot showing the calculated temperature profile
ax[3].plot(planet_venus.radii / 1.e3, planet_venus.temperature)
ax[3].set_ylabel('Temperature (K)')
ax[3].set_xlabel('Radius (km)')
ax[3].set_ylim(0.,)

ax[3].legend()

for i in range(2):
    ax[i].set_xticklabels([])
for i in range(4):
    ax[i].set_xlim(0., max(planet_venus.radii) / 1.e3)
    ax[i].set_ylim(0., maxy[i])

fig.set_tight_layout(True)
plt.show()
