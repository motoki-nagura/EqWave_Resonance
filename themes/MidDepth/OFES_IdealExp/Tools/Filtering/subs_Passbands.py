import numpy as np

def get_filter_km_60days():
    k_lowcut, k_highcut, m_lowcut, m_highcut = np.zeros((4,4))
    k_tap, m_tap = np.zeros((2,4))

    #    Rossby
    k1l, k1r, m1l, m1u = -2.0e-5, -0.2e-5, -0.6e-2,  0.6e-2
    k1_tap, m1_tap     =  4.5e-6,  0.4e-2

    k_lowcut[0], k_highcut[0], m_lowcut[0], m_highcut[0] = k1l, k1r, m1l, m1u
    k_tap[0], m_tap[0] = k1_tap, m1_tap

    #    Off resonance (k < 0, m > 0)
    k0l, k0r, m0l, m0u = -0.3e-5, -1.5e-5,  0.9e-2,  1.9e-2
    k0_tap, m0_tap     =  3.0e-6,  0.5e-3

    k_lowcut[1], k_highcut[1], m_lowcut[1], m_highcut[1] = k0r, k0l, m0l, m0u
    k_tap[1], m_tap[1] = k0_tap, m0_tap

    #    Kelvin (k > 0, m > 0)
    k0l, k0r, m0l, m0u =  0.3e-5,  1.5e-5,  0.6e-2,  2.1e-2
    k0_tap, m0_tap     =  3.0e-6,  0.5e-3

    k_lowcut[2], k_highcut[2], m_lowcut[2], m_highcut[2] = k0l, k0r, m0l, m0u
    k_tap[2], m_tap[2] = k0_tap, m0_tap

    #    Kelvin (k > 0, m < 0)
    k0l, k0r, m0l, m0u =  0.3e-5,  1.5e-5, -0.7e-2, -2.0e-2
    k0_tap, m0_tap     =  3.0e-6,  0.5e-3

    k_lowcut[3], k_highcut[3], m_lowcut[3], m_highcut[3] = k0l, k0r, m0u, m0l
    k_tap[3], m_tap[3] = k0_tap, m0_tap

    l_cut = 112    #   Edge effect is non negligible from 0:lcut and -lcut:
                   #    See Analysis/Filtering/filtering/check/out_Rossby-waves_60dy.txt

    return k_lowcut, k_highcut, k_tap, m_lowcut, m_highcut, m_tap, l_cut


#def get_filter_km_60days():
#    k_lowcut, k_highcut, m_lowcut, m_highcut = np.zeros((4,4))
#    k_tap, m_tap = np.zeros((2,4))
#
#    k1l, k1r, m1l, m1u = -2.0e-5, -0.2e-5, -0.6e-2, 0.6e-2   #  Rossby
#    k1_tap, m1_tap     =  4.5e-6,  0.4e-2
#
#    k0l, k0r, m0l, m0u =  0.3e-5,  1.5e-5,  0.9e-2, 1.9e-2   #  Off resonance / Kelvin
#    k0_tap, m0_tap     =  3.0e-6,  0.5e-3
#
#    k_lowcut[0], k_highcut[0], m_lowcut[0], m_highcut[0] =  k1l,  k1r,  m1l,  m1u   #  Rossby
#    k_lowcut[1], k_highcut[1], m_lowcut[1], m_highcut[1] = -k0r, -k0l,  m0l,  m0u   #  k < 0,  m > 0
#    k_lowcut[2], k_highcut[2], m_lowcut[2], m_highcut[2] =  k0l,  k0r,  m0l,  m0u   #  k > 0,  m > 0
#    k_lowcut[3], k_highcut[3], m_lowcut[3], m_highcut[3] =  k0l,  k0r, -m0u, -m0l   #  k > 0,  m < 0
#
#    k_tap[0], m_tap[0] = k1_tap, m1_tap  #  Rossby
#    k_tap[1], m_tap[1] = k0_tap, m0_tap  #  Off resonance / Kelvin
#    k_tap[2], m_tap[2] = k0_tap, m0_tap
#    k_tap[3], m_tap[3] = k0_tap, m0_tap
#
#    l_cut = 112    #   Edge effect is non negligible from 0:lcut and -lcut:
#                   #    See Analysis/Filtering/filtering/check/out_Rossby-waves_60dy.txt
#
#    return k_lowcut, k_highcut, k_tap, m_lowcut, m_highcut, m_tap, l_cut


def get_filter_km_90days():
    k_lowcut, k_highcut, m_lowcut, m_highcut = np.zeros((4,4))
    k_tap, m_tap = np.zeros((2,4))

    k1l, k1r, m1l, m1u = -2.0e-5, -0.2e-5, -0.6e-2, 0.6e-2   #  Rossby
    k1_tap, m1_tap     =  4.5e-6,  0.4e-2

    k0l, k0r, m0l, m0u =  0.3e-5,  1.5e-5,  0.8e-2, 2.5e-2   #  Kelvin
    k0_tap, m0_tap     =  3.0e-6,  0.5e-3

    koffl, koffr, moffl, moffu = -1.5e-5, -0.3e-5,  0.8e-2, 2.0e-2  #  Off resonance

    k_lowcut[0], k_highcut[0], m_lowcut[0], m_highcut[0] = k1l,   k1r,   m1l,   m1u   #  Rossby
    k_lowcut[1], k_highcut[1], m_lowcut[1], m_highcut[1] = koffl, koffr, moffl, moffu #  Off resonant
    k_lowcut[2], k_highcut[2], m_lowcut[2], m_highcut[2] = k0l,   k0r,   m0l,   m0u   #  k > 0,  m > 0
    k_lowcut[3], k_highcut[3], m_lowcut[3], m_highcut[3] = k0l,   k0r,  -m0u,  -m0l   #  k > 0,  m < 0

    k_tap[0], m_tap[0] = k1_tap, m1_tap  #  Rossby
    k_tap[1], m_tap[1] = k0_tap, m0_tap  #  Off resonance / Kelvin
    k_tap[2], m_tap[2] = k0_tap, m0_tap
    k_tap[3], m_tap[3] = k0_tap, m0_tap

    l_cut = 168    #   Edge effect is non negligible from 0:lcut and -lcut:
                   #    See Analysis/Filtering/filtering/check/out_Rossby-waves_90dy.txt

    return k_lowcut, k_highcut, k_tap, m_lowcut, m_highcut, m_tap, l_cut

