# Fits of the GTM by ugtm 2.3.0 (Gaspar 2018, MIT licence), an independent
# implementation, recorded as the reference of test-gtm.R. Run by
# make-gtm-reference.R, which writes the data and reads the results:
#
#   python3 make-gtm-reference.py <directory>
#
# with ugtm on the Python path. The directory holds data.csv (the
# observations, one per row, without header); the script writes there the
# latent points, the centres and the basis functions, the initial model,
# and the model after 1, 2 and 10 iterations of the EM algorithm, each
# started from the initial model.
import os
import sys

import numpy as np
from ugtm import ugtm_gtm

directory = sys.argv[1]
data = np.loadtxt(os.path.join(directory, "data.csv"), delimiter=",")
k, m, s, regul = 6, 3, 0.3, 0.1


def save(name, values):
    np.savetxt(os.path.join(directory, name + ".csv"),
               np.atleast_2d(values), delimiter=",", fmt="%.17g")


initial = ugtm_gtm.initialize(data, k, m, s)
save("latent", initial.matX)
save("centres", initial.matM)
save("width", np.array([initial.rbfWidth]))
save("phi", initial.matPhiMPlusOne)
save("w0", initial.matW)
save("y0", initial.matY)
save("beta_inv0", np.array([initial.betaInv]).ravel())
for niter in (1, 2, 10):
    fitted = ugtm_gtm.optimize(data, initial, regul, niter, verbose=False)
    save("w%d" % niter, fitted.matW)
    save("y%d" % niter, fitted.matY)
    save("beta_inv%d" % niter, np.array([fitted.betaInv]).ravel())
    save("r%d" % niter, fitted.matR)
    save("means%d" % niter, fitted.matMeans)
