import sys

sys.path.append("..")

from interfaces import kite
from interfaces import custom
from interfaces import lattice as latt
import numpy as np

dir1 = sys.argv[1]
Nx = int(sys.argv[2])
Ny = int(sys.argv[3])
ths = int(sys.argv[4])
W = np.abs(float(sys.argv[5]))
flag = int(sys.argv[6])
seed = int(sys.argv[7])
ND = int(sys.argv[8])
M = int(sys.argv[9])

def haldane(
    a0=1.0,
    t=1.0,

    # --------------------------------------------------------
    # 1st-neighbour A-B hopping
    # --------------------------------------------------------
    nn1=1.00,
    nn2=0.76,
    nn3=1.22,

    # --------------------------------------------------------
    # Complex Haldane NNN amplitudes
    # --------------------------------------------------------
    h2A=(0.040, 0.060, 0.025),
    h2B=(0.055, 0.030, 0.050),

    phiH=np.pi / 2,

    # --------------------------------------------------------
    # Additional real NNN hoppings
    # --------------------------------------------------------
    u2A=(0.060, -0.025, 0.020),
    u2B=(-0.035, 0.050, -0.015),

    # --------------------------------------------------------
    # Third-neighbour A-B hoppings
    # --------------------------------------------------------
    t3_1=0.10,
    t3_2=-0.035,
    t3_3=0.065,

    # --------------------------------------------------------
    # Semenoff mass
    # --------------------------------------------------------
    M=0.13,

    mu0=0.0,

    # --------------------------------------------------------
    # Rotate whole lattice
    #
    # pi/2 = +90 degrees
    # 0    = original orientation
    # --------------------------------------------------------
    theta_rot=np.pi / 2,
):

    # ========================================================
    # GEOMETRY
    # ========================================================

    acc = a0 / np.sqrt(3.0)

    a1 = a0 * np.array([
        0.5,
        np.sqrt(3.0) / 2.0
    ])

    a2 = a0 * np.array([
        -0.5,
        np.sqrt(3.0) / 2.0
    ])

    rA = np.array([
        0.0,
        -acc / 2.0
    ])

    rB = np.array([
        0.0,
        acc / 2.0
    ])

    # ========================================================
    # OPTIONAL ROTATION
    #
    # This is equivalent to Quantica.transform!(h, r -> R*r)
    # ========================================================

    c = np.cos(theta_rot)
    s = np.sin(theta_rot)

    R = np.array([
        [c, -s],
        [s,  c]
    ])

    a1 = R @ a1
    a2 = R @ a2

    rA = R @ rA
    rB = R @ rB

    # ========================================================
    # LATTICE
    # ========================================================

    lat = latt.Lattice(
        a1=a1,
        a2=a2
    )

    # +M on A and -M on B
    lat.add_sublattices(
        ("A", rA, mu0 + M),
        ("B", rB, mu0 - M),
    )

    # ========================================================
    # 1st NEIGHBOURS
    #
    # Original bond vectors:
    #
    # [0,  0] : +e1
    # [0, -1] : +e2
    # [-1, 0] : +e3
    #
    # The whole geometry has already been rotated above.
    # ========================================================

    ta = t * nn1
    tb = t * nn2
    tc = t * nn3

    lat.add_hoppings(

        ([0,  0], "A", "B", -ta),

        ([0, -1], "A", "B", -tb),

        ([-1, 0], "A", "B", -tc),
    )

    # ========================================================
    # 2nd NEIGHBOURS / HALDANE TERMS
    #
    # Three positive Bravais translations:
    #
    #   d1 =  a1        -> [ 1,  0]
    #   d2 =  a2        -> [ 0,  1]
    #   d3 =  a1 - a2   -> [ 1, -1]
    #
    # For the chirality convention used in the Quantica code:
    #
    #   nu(d1) = -1
    #   nu(d2) = +1
    #   nu(d3) = +1
    #
    # Reverse hoppings are supplied automatically by pybinding
    # as the Hermitian conjugates.
    # ========================================================

    nnn_cells = (
        [1,  0],
        [0,  1],
        [1, -1],
    )

    nu = (
        -1.0,
        +1.0,
        +1.0,
    )

    hoppings_nnn = []

    for j in range(3):

        # ----------------------------------------------------
        # A sublattice
        #
        # -( u2A + h2A exp(+i nu phiH) )
        # ----------------------------------------------------

        amp_A = -(
            u2A[j]
            +
            h2A[j] * np.exp(
                1j * nu[j] * phiH
            )
        )

        # ----------------------------------------------------
        # B sublattice
        #
        # Opposite Haldane circulation:
        #
        # -( u2B + h2B exp(-i nu phiH) )
        # ----------------------------------------------------

        amp_B = -(
            u2B[j]
            +
            h2B[j] * np.exp(
                -1j * nu[j] * phiH
            )
        )

        hoppings_nnn.append(
            (
                nnn_cells[j],
                "A",
                "A",
                amp_A
            )
        )

        hoppings_nnn.append(
            (
                nnn_cells[j],
                "B",
                "B",
                amp_B
            )
        )

    lat.add_hoppings(*hoppings_nnn)

    # ========================================================
    # THIRD-NEIGHBOUR A-B HOPPING
    #
    # distance = 2 acc
    #
    # The three corresponding cell translations are
    #
    # [-1, -1] -> axis 1
    # [-1, +1] -> axis 2
    # [+1, -1] -> axis 3
    #
    # exactly reproducing the direction classification of
    # the Quantica model.
    # ========================================================

    lat.add_hoppings(

        ([-1, -1], "A", "B", -t3_1),

        ([-1,  1], "A", "B", -t3_2),

        ([ 1, -1], "A", "B", -t3_3),
    )

    return lat


def main():
    lattice = haldane()
    nx = ny = int(np.sqrt(ths+0.1))
    lx = Nx
    ly = Ny
    mode = "open"

#    pol_A = int(mem * (1 + (18.0 / (eta / energy_scale)) // mem))
#    pol_B = int(mem * (1 + (6.0 / (sigma / energy_scale)) // mem))
#    mm = max(pol_A, pol_B)
#    pol_A = mm
#    pol_B = mm

    pol_A = M
    pol_B = M

    if len(dir1) == 3:
        d1, d2, d3 = dir1
    else:
        print("Expected exactly 3 elements.")

    v1 = "v"+d1
    v2 = "v"+d2
    r_s = "r"+d3

    anticom11 = v1 + "." + r_s
    anticom12 = r_s + "." + v1

    anticom21 = v2 + "." + r_s
    anticom22 = r_s + "." + v2



    configuration = kite.Configuration(
        divisions=[nx, ny],
        length=[lx, ly],
        boundaries=[mode, mode],
        is_complex=True,
        precision=1,
        spectrum_range=[-W/2 -3.3,W/2 +  3.3],
        seed_h=seed,
        seed_v=seed
    )
    calculation = kite.Calculation(configuration)

        # add Disorder
    disorder = kite.Disorder(lattice)
    disorder.add_disorder('A', 'Uniform', 0.0, W  / np.sqrt(12) )
    disorder.add_disorder('B', 'Uniform', 0.0, W  / np.sqrt(12) )

    if flag == 0:
        A = custom.Vertex(pol_A, [[1.0j, anticom11], [1.0j, anticom12]])
        B = custom.Vertex(pol_B, [[1.0j, v2]])
    else:
        A = custom.Vertex(pol_A, [[1.0j, v1]])
        B = custom.Vertex(pol_B, [[1.0j, anticom21], [1.0j, anticom22]])

    calculation.custom_two(
        stream_=[A, B],
        num_random_=1,
        num_disorder_=ND,
        num_points_=1000,
        temperature_=0.01,
    )
    output_file = "haldane_dis.h5"
    kite.config_system(lattice, configuration, calculation, filename=output_file, disorder = disorder)
    return output_file

if __name__ == "__main__":
    output = main()
    print(output, file=sys.stderr)
