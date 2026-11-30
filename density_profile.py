def const_dens(r):
    dens = 5515.1
    return dens


def lin_dens(r):
    d_core = 7000
    d_crust = 4000
    R = 6371000
    dens = d_core*(1 - r/R) + d_crust*r/R
    return dens


def venus_dens_homo(r):
    if r <= 4790260.949813106:
        return 7526.549815876255
    elif r <= 6031800.0:
        return 3000
    else:
        return 2900
