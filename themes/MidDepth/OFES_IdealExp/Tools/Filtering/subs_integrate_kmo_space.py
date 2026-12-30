import numpy as np
from scipy.integrate import trapezoid


def integrate_kmω_space(psd, ft, fz, fx, ft_range, fz_range, fx_range):
    """Integrate the union of a region and its simultaneous sign reflection.

    PSD axes are ordered (ft, fz, fx). Overlap is counted only once.
    """
    ranges = [tuple(sorted(r)) for r in (ft_range, fz_range, fx_range)]
    reflected = [(-hi, -lo) for lo, hi in ranges]

    integral  = integrate_region(psd, ft, fz, fx, *ranges)
    integral += integrate_region(psd, ft, fz, fx, *reflected)

    overlap = [(max(a, c), min(b, d))
               for (a, b), (c, d) in zip(ranges, reflected)]
    #  a-------b
    #      c-------d       overlap = (c,b)
    if all(lo < hi for lo, hi in overlap):
        integral -= integrate_region(psd, ft, fz, fx, *overlap) # subtract

    return integral


def integrate_region(arr, t, z, x, t_range, z_range, x_range):
    """ Compute definite integral in (t,z,x) space

           Input:
              arr[:,:,:]       :  Must be a 3D array
              t[:], z[:], x[:] :  Coordinates
              t_range[0:1]     :  Range in t to integrate
              z_range[0:1]     :           z
              x_range[0:1]     :           x

           Output:
              integral_tzx     :  Result (scalar)
    """

    # Mask corresponding to integral range
    mt = (t >= t_range[0]) & (t <= t_range[1])
    mz = (z >= z_range[0]) & (z <= z_range[1])
    mx = (x >= x_range[0]) & (x <= x_range[1])

    # Cut out the region to integrate
    arr_sub = arr[np.ix_(mt, mz, mx)]

    t_sub = t[mt]
    z_sub = z[mz]
    x_sub = x[mx]

    # Integrate in x
    integral_x   = trapezoid(arr_sub,     x=x_sub, axis=2)

    # Integrate in z
    integral_zx  = trapezoid(integral_x,  x=z_sub, axis=1)

    # Integrate in t
    integral_tzx = trapezoid(integral_zx, x=t_sub, axis=0)

    return integral_tzx
