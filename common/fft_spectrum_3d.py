import numpy as np
import pyfftw

def fft_spectrum_3d ( var, xcrd, ycrd, tcrd, verbose_check=False ):
    """
----------------------------------------------------------------------------
     3D Power spectrum by FFT
----------------------------------------------------------------------------

----------------------------------------------------------------------------
 Input

     var[{time},{lat},{lon}] :  Input data
    xcrd[{lon}]              :  X coordinate
    ycrd[{lat}]              :  Y coordinate
    tcrd[{time}]             :  T coordinate

 Output

    psd[{freq_t},{freq_y},{freq_x}] :  Power spectrum density;  Unit is (var**2) *xcrd *ycrd *tcrd
    freq_x[{freq_x}]                :  Frequency in X space;  Unit is 1/xcrd
    freq_y[{freq_y}]                :  Frequency in Y space;  Unit is 1/ycrd
    freq_t[{freq_t}]                :  Frequency in T space;  Unit is 1/tcrd

 Note:
        Thomson and Emery (2024)   <======>  Thomson and Emery (2014)
             Eq. (5.67a)                            Eq. (5.24b)
                 (5.76a)                                (5.33a)
                 (5.72)                                 (5.29)
                 (5.78)                                 (5.35)

----------------------------------------------------------------------------"""

    dx, dy, dt = xcrd[ 1]-xcrd[0], ycrd[ 1]-ycrd[0], tcrd[ 1]-tcrd[0]   #  grid intervals

    nt, ny, nx = var.shape
    xlen, ylen, tlen = nx *dx, ny *dy, nt *dt                           #  length of coordinates

    Yk = pyfftw.interfaces.numpy_fft.fftn(var, axes=(0,1,2), threads=8) *dx *dy *dt  #  multi-threaded (sped up by 20%)

    #Yk = np.fft.fftn(var, axes=(0,1,2)) *dx *dy *dt

    #     dx, dy, and dt are multiplied to Yk above. This is due to the discrete sampling
    #       (see Eq. (5.67a) and the discussion below in Thomson and Emery 2024) and the
    #       formulation of numpy fft2 (see
    #       https://numpy.org/doc/stable/reference/routines.fft.html#higher-dimensions)

    freq_x = np.fft.fftfreq(len(xcrd), d=dx)
    freq_y = np.fft.fftfreq(len(ycrd), d=dy)
    freq_t = np.fft.fftfreq(len(tcrd), d=dt)

    psd = np.abs(Yk)**2 /xlen /ylen /tlen      # (*)      #  Eq.(5.76a) in Thomson and Emery (2024)

    ix_1neg = np.min(np.argwhere( freq_x < 0. )[:,0])     #  first negative frequency in freq_x
    freq_x = np.roll(freq_x, -ix_1neg)                    #  shift the array
    psd    = np.roll(psd,    -ix_1neg, axis=2)
    del ix_1neg

    iy_1neg = np.min(np.argwhere( freq_y < 0. )[:,0])     #  first negative frequency in freq_y
    freq_y = np.roll(freq_y, -iy_1neg)                    #  shift the array
    psd    = np.roll(psd,    -iy_1neg, axis=1)
    del iy_1neg

    lt_1neg = np.min(np.argwhere( freq_t < 0. )[:,0])     #  first negative frequency in freq_t
    freq_t = np.roll(freq_t, -lt_1neg)                    #  shift the array
    psd    = np.roll(psd,    -lt_1neg, axis=0)
    del lt_1neg

    freq_t = freq_t*(-1.)        #  The sign of frequency in time is inverted. Eastward propagating
                                 #    signals are in the quadrant with positive k and positive omega.

    #    Check Perseval's theorem (Below Eq. (5.72) in Thomson and Emery 2024)
    #         *** (Note) Δf must be in cycles per XXX, rather than radians per XXX !!! ***
    if verbose_check:
      lhs = dx *dy *dt *np.sum( np.abs(var)**2 )
      rhs = np.sum(psd)                 #  (Note) Δf is multiplied at (*)

      print("Check Eq. (5.72) in Thomson and Emery (2024), Perseval's theorem")
      print(f"    lhs, rhs = {lhs:10.4e}, {rhs:10.4e};  "
                f"Relative error: {abs(lhs-rhs)/lhs:15.8e}")

    return psd, freq_x, freq_y, freq_t
