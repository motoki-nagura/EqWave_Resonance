from dataclasses import dataclass

@dataclass(slots=True)
class BoxPlot:
    k3_inc1: list[float] | None = None  # float list
    m3_inc1: list[float] | None = None
    k3_exc1: list[float] | None = None
    m3_exc1: list[float] | None = None
    k3_exc2: list[float] | None = None
    m3_exc2: list[float] | None = None

def k3m3_space_TargetRange(TRIAD, TARGET_WAVE3):
    """ Wavenumber range in k3-m3 space for bispectral maxima """

    boxP = BoxPlot()

    match TRIAD:
        case "180-90-60day":
            match TARGET_WAVE3:
                case "Rossby":
                    boxP.k3_inc1, boxP.m3_inc1 = [-1.8e-5, 0.0e-5], [-0.4e-2, 0.4e-2]
                case "BoundWaves":
                    boxP.k3_inc1, boxP.m3_inc1 = [-1.6e-5,-0.3e-5], [ 0.6e-2, 1.9e-2]
#                    boxP.k3_inc1, boxP.m3_inc1 = [-1.6e-5,-1.0e-5], [ 0.6e-2, 1.4e-2] # narower box
                case "Rossby_m<0":
                    boxP.k3_inc1, boxP.m3_inc1 = [-1.5e-5,-0.5e-5], [-0.4e-2,-0.1e-2]
                case _:
                    raise ValueError("k3m3_space_TargetRange: Invalid input of TARGET_WAVE3 = "
                                     "{TARGET_WAVE3}")
        case "180-180-90day":
            match TARGET_WAVE3:
                case "Rossby":
                    boxP.k3_inc1, boxP.m3_inc1 = [-2.0e-5, 0.0e-5], [-0.8e-2, 0.8e-2] #  include
                    boxP.k3_exc1, boxP.m3_exc1 = [-0.5e-5, 0.0e-5], [ 0.5e-2, 0.8e-2] #  exclude
                    boxP.k3_exc2, boxP.m3_exc2 = [-0.7e-5, 0.0e-5], [ 0.6e-2, 0.8e-2] #  exclude
                case "BoundWaves":
                    boxP.k3_inc1, boxP.m3_inc1 = [-1.0e-5,-0.3e-5], [ 0.6e-2, 1.5e-2] #  include
                    boxP.k3_exc1, boxP.m3_exc1 = [-1.0e-5,-0.7e-5], [ 0.6e-2, 0.8e-2] #  exclude
                case "Rossby_m<0":
                    boxP.k3_inc1, boxP.m3_inc1 = [-0.80e-5,-0.50e-5], [-0.65e-2,-0.05e-2]
                case _:
                    raise ValueError("k3m3_space_TargetRange: Invalid input of TARGET_WAVE3 = "
                                     "{TARGET_WAVE3}")

        case _:
            raise ValueError("k3m3_space_TargetRange: Invalid input of TRIAD = {TRIAD}")

    return boxP
