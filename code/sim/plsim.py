"""Python interface of plsim.c: trajectories, returns to a section, Lyapunov exponents and averages of observables of
continuous piecewise-linear systems  z' = A0 z + W sat(z) + b, with the exact flow of each region (Taylor series)."""
import os, ctypes, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
_so = os.path.join(HERE, "libplsim.so")
if not os.path.exists(_so) or os.path.getmtime(_so) < os.path.getmtime(os.path.join(HERE, "plsim.c")):
    subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", _so, os.path.join(HERE, "plsim.c"), "-lm"])
_L = ctypes.CDLL(_so)
_d = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"); _i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
_L.returns.argtypes = [ctypes.c_int, _d, _d, _d, _d, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double, _d, _d]
_L.lyap.argtypes = [ctypes.c_int, _d, _d, _d, _d, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double, _d, _d, ctypes.c_int, _i, _i, _d, ctypes.c_int, ctypes.c_double, _d]
_L.orbit_integrals.argtypes = [ctypes.c_int, _d, _d, _d, _d, _i, ctypes.c_double, ctypes.c_double, _d, ctypes.c_int, _i, _i, _d]
_L.orbit_integrals.restype = ctypes.c_double


class PLSim:
    def __init__(self, A0, W, b):
        self.A0 = np.ascontiguousarray(A0, float); self.W = np.ascontiguousarray(W, float); self.b = np.ascontiguousarray(b, float)
        self.n = len(self.b)

    def returns(self, z0, kap, s=1.0, up=1, ttrans=1000.0, nret=10000, tmax=1e7, hmax=0.05):
        z = np.array(z0, float); P = np.zeros((nret, self.n)); T = np.zeros(nret)
        c = _L.returns(self.n, self.A0, self.W, self.b, z, kap, s, up, ttrans, nret, tmax, hmax, P, T)
        return P[:max(c, 0)], T[:max(c, 0)], z, c

    def lyap(self, z0, nv, ttrans=1000.0, nb=20, tb=1000.0, hmax=0.05, pairs=(), kap=0, s=1.0):
        z = np.array(z0, float); L = np.zeros((nb, max(nv, 1))); Iz = np.zeros((nb, self.n)); no = len(pairs)
        oi = np.array([p[0] for p in pairs] or [0], np.int32); oj = np.array([p[1] for p in pairs] or [0], np.int32)
        I2 = np.zeros((nb, max(no, 1))); R = np.zeros(nb)
        _L.lyap(self.n, self.A0, self.W, self.b, z, nv, ttrans, nb, tb, hmax, L, Iz, no, oi, oj, I2, kap, s, R)
        return L, Iz, I2[:, :no], R, z

    def orbit_integrals(self, z0, D0, T, pairs=(), hmax=0.05):
        z = np.array(z0, float); Iz = np.zeros(self.n); no = len(pairs)
        oi = np.array([p[0] for p in pairs] or [0], np.int32); oj = np.array([p[1] for p in pairs] or [0], np.int32); I2 = np.zeros(max(no, 1))
        e = _L.orbit_integrals(self.n, self.A0, self.W, self.b, z, np.array(D0, np.int32), T, hmax, Iz, no, oi, oj, I2)
        return Iz, I2[:no], e


def mean_err(x):
    """mean and standard error of batch means"""
    x = np.asarray(x, float)
    return x.mean(0), x.std(0, ddof=1) / np.sqrt(len(x))
