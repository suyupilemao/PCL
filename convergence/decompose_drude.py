import numpy as np
import sympy as sp
import itertools
import json
from deom import benchmark, convert, decompose_spe, complex_2_json, init_qmd
import sys
import time
import subprocess
from matplotlib import pyplot as plt
from scipy.linalg import expm as matrix_exp

def fit_cw(w, etal, expn):
  cw = np.zeros_like(w, dtype=complex)
  for i in range(len(etal)):
    cw += etal[i] / (expn[i] - 1j * w)
  return cw

for npsd, (gam, lamd) in itertools.product(
    [1],  # npsd
    [(1, 1)],  # gam,lamd
):
    nmod = 1
    temp = 2
    # temp = 0.001
    beta = 1 / temp

    w_sp, lamd_sp, gamma_sp, beta_sp = sp.symbols(
        r"\omega, \lambda, \gamma, \beta", real=True)

    phixx_sp = 1 * lamd_sp * gamma_sp / (gamma_sp - sp.I * w_sp)
    # phixx_sp = 2 * lamd_sp * (w_sp / gamma_sp)**3 / (1 + (w_sp / gamma_sp)**4)

    spe_vib_sp = phixx_sp
    sp_para_dict = {lamd_sp: lamd, gamma_sp: gam}
    condition_dict = {}
    para_dict = {'beta': beta}
    etal, etar, etaa, expn = decompose_spe(spe_vib_sp, w_sp, sp_para_dict, para_dict,
                                           condition_dict, npsd)

    w = np.linspace(-10, 10, 10000)
    jw = 1 * lamd * gam / (gam - 1j * w)
    cw = jw.imag / (1 - np.exp(-beta * w))
    plt.plot(w, cw, label='Exact')
    plt.plot(w, fit_cw(w, etal, expn).real, label='Fitted', linestyle='--')
    plt.xlabel(r"$\omega$")
    plt.ylabel(r"$c_{\rm B}(\omega)$")
    plt.legend(frameon=False)
    plt.savefig("fit_cw.pdf", bbox_inches='tight')

    np.savetxt("etal.dat", etal)
    np.savetxt("expn.dat", expn)
    np.savetxt("etar.dat", etar)
    # np.savetxt("etaa.dat", etaa)

    np.savez("decompose.npz", etal=etal, expn=expn, etar=etar, etaa=etaa)
