import numpy as np

def mycentral(Lx, Ly):
    div = [2, 2]
    Ndiv = [Lx / div[0], Ly / div[1]]
    N_unit_cells = Lx * Ly
    window = 80

    imp_posA = np.zeros([1, 2], dtype="int")

    # Fig1
    # imp_posA[0, 0] = Lx / 2 - 20
    # imp_posA[0, 1] = Ly / 2 + 20

    # imp_posA[1, 0] = Lx / 2 + 25
    # imp_posA[1, 1] = Ly / 2 - 15

    imp_posA[0, 0] = Lx / 2
    imp_posA[0, 1] = Ly / 2

    # imp_posA[1, 0] = Lx / 2 + 1
    # imp_posA[1, 1] = Ly / 2 + 1
    return imp_posA

def myoff(Lx, Ly):
    div = [2, 2]
    Ndiv = [Lx / div[0], Ly / div[1]]
    N_unit_cells = Lx * Ly
    window = 80

    imp_posA = np.zeros([1, 2], dtype="int")

    # Fig1
    # imp_posA[0, 0] = Lx / 2 - 20
    # imp_posA[0, 1] = Ly / 2 + 20

    # imp_posA[1, 0] = Lx / 2 + 25
    # imp_posA[1, 1] = Ly / 2 - 15

    imp_posA[0, 0] = Lx / 2 - 1
    imp_posA[0, 1] = Ly / 2
    return imp_posA
