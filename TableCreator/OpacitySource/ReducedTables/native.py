"""Typed interface to the native producer and direct physics controls."""
import ctypes as C
import math
import numpy as np

class Native:
    def __init__(self, path):
        self.lib = C.CDLL(str(path))
        d = C.c_double
        i = C.c_int
        a = np.ctypeslib.ndpointer(dtype=np.float64, flags="F_CONTIGUOUS")
        ia = np.ctypeslib.ndpointer(dtype=np.int32, flags="F_CONTIGUOUS")
        ptr = C.POINTER
        self.lib.rt_constants.argtypes = [a]
        self.lib.rt_physics_constants.argtypes = [a]
        self.lib.rt_couplings.argtypes=[i,a]
        self.lib.rt_kmev.restype=d
        self.lib.rt_baryons.argtypes = [d,d,d,i,i,i,a,a,a,a,a,a]
        self.lib.rt_shifted_point.argtypes = [i,d,d,d,d,i,a,ptr(d),ptr(i)]
        self.lib.rt_set_threads.argtypes=[i]
        self.lib.rt_max_threads.restype=i
        self.lib.rt_generate_shifted.argtypes=[i,i,a,i,a,i,a,i,i,a,ptr(i),ia]
        self.lib.rt_neutral_basis.argtypes=[i,d,d,d,d,i,a,ptr(d),ptr(i)]
        self.lib.rt_generate_emab.argtypes=[i,i,a,i,i,i,a,a,i,i,ia,a,ptr(i),ia]
        self.lib.rt_coeff.argtypes = [i, ia, d, d, a, i, i, a, ptr(i)]
        self.lib.rt_primitive.argtypes = [i, d, d, d, d, i, a, ptr(i)]
        self.lib.rt_neutral.argtypes = [i, d, d, d, d, i, a, ptr(i)]
        self.lib.rt_neutral_segmented.argtypes = [i,d,d,d,d,i,a,ptr(i)]
        self.lib.rt_primitive_segmented.argtypes = [i,d,d,d,d,i,a,ptr(i)]
        self.lib.rt_reference.argtypes = [d, d, d, d, d, i, a]
        self.lib.rt_emab_reference.argtypes = [i,ia,d,d,d,a,i,ptr(d)]
        self.constants = np.zeros(6)
        self.lib.rt_constants(self.constants)
        self.physics_constants=np.zeros(20)
        self.lib.rt_physics_constants(self.physics_constants)
        self.kmev=self.lib.rt_kmev()

    def threads(self,count):
        self.lib.rt_set_threads(count)
        return self.lib.rt_max_threads()

    def couplings(self,process):
        v=np.zeros(3);self.lib.rt_couplings(process,v);return v

    def generate_shifted(self,slot,energies,temperatures,xis,order=16):
        e=np.array(energies,dtype=np.float64,order='F')
        t=np.array(temperatures,dtype=np.float64,order='F')
        x=np.array(xis,dtype=np.float64,order='F')
        nf=6 if slot in [4,8] else 2
        values=np.empty((nf,len(e),len(e),len(t),len(x)),order='F')
        status=C.c_int();failed=np.zeros(4,dtype=np.int32)
        self.lib.rt_generate_shifted(slot,len(e),e,len(t),t,len(x),x,order,nf,values,C.byref(status),failed)
        if status.value:raise ValueError(('table generation',slot,status.value,failed.tolist()))
        return np.moveaxis(values,0,-1)

    def neutral_basis(self,slot,e1,e3,t,xi,order=128):
        values=np.zeros(6);origin=C.c_double();status=C.c_int()
        self.lib.rt_neutral_basis(slot,e1,e3,t,xi,order,values,C.byref(origin),C.byref(status))
        if status.value:raise ValueError(('neutral basis generation',slot,e1,e3,t,xi,status.value))
        return values,origin.value

    def generate_emab(self,reaction,energies,temperatures,baryons,order=128,terms=16,corrections=(1,1,0)):
        e=np.array(energies,dtype=np.float64,order='F')
        t=np.array(temperatures,dtype=np.float64,order='F')
        b=np.array(baryons,dtype=np.float64,order='F')
        if b.ndim!=4 or b.shape[0]!=6 or b.shape[2]!=len(t):
            raise ValueError(('baryon array shape',b.shape,len(t)))
        values=np.empty((terms,len(e),*b.shape[1:]),order='F')
        status=C.c_int();failed=np.zeros(4,dtype=np.int32)
        self.lib.rt_generate_emab(reaction,len(e),e,b.shape[1],len(t),b.shape[3],t,b,order,terms,
            np.array(corrections,dtype=np.int32),values,C.byref(status),failed)
        if status.value:raise ValueError(('EmAb generation',reaction,status.value,failed.tolist()))
        return values

    def baryons(self,rho,t,yp,axes,fields,offsets):
        out=np.zeros(6)
        r,tt,y=axes
        self.lib.rt_baryons(rho,t,yp,len(r),len(tt),len(y),r,tt,y,fields,offsets,out)
        return out

    def shifted(self,slot,e1,e3,t,xi,order=16):
        out=np.zeros((4,2),order='F');origin=C.c_double();status=C.c_int()
        self.lib.rt_shifted_point(slot,e1,e3,t,xi,order,out,C.byref(origin),C.byref(status))
        if status.value:raise ValueError(('shifted generation',slot,e1,e3,t,xi,status.value))
        return out,origin.value

    def coefficients(self, reaction, e, t, baryons, nquad=128, terms=16, corrections=(1,1,0)):
        out = np.zeros(terms)
        status = C.c_int()
        self.lib.rt_coeff(reaction, np.array(corrections, dtype=np.int32),
                          e, t, np.array(baryons, dtype=np.float64),
                          nquad, terms, out, C.byref(status))
        if status.value:
            raise ValueError(("coefficient generation", reaction, e, t, status.value))
        return out

    def primitive(self, p, e1, e3, t, eta, ntheta=128,segmented=False):
        out = np.zeros((4,2), order="F")
        status = C.c_int()
        f=self.lib.rt_primitive_segmented if segmented else self.lib.rt_primitive
        f(p,e1,e3,t,eta,ntheta,out,C.byref(status))
        if status.value:
            raise ValueError(("primitive generation",p,e1,e3,t,eta,status.value))
        return out

    def blocked_logs(self,p,e1,e3,t,eta,ntheta=128):
        """Equal-bath NES/NMS, returned as log(Phi0 +/- Phi1/3)."""
        b = eta-(e1-e3)/t
        a = self.primitive(p,e1,e3,t,eta,ntheta)
        if eta == b:
            return a[0]+np.log(a[2])
        bb = self.primitive(p,e1,e3,t,b,ntheta)
        high,low = (a,bb) if eta>b else (bb,a)
        delta=high[0]-low[0]
        if np.any(delta<=0):
            raise ValueError(("nonmonotone producer",p,e1,e3,t,eta,b,delta))
        return (high[0]+np.log(-np.expm1(-delta))
                -math.log(-math.expm1(-abs(eta-b)))+min(eta-b,0.))

    def neutral(self,p,e1,e3,t,eta,ntheta=128,segmented=False):
        out=np.zeros((4,2),order="F")
        status=C.c_int()
        f=self.lib.rt_neutral_segmented if segmented else self.lib.rt_neutral
        f(p,e1,e3,t,eta,ntheta,out,C.byref(status))
        if status.value:
            raise ValueError(("neutral generation",p,e1,e3,t,eta,status.value))
        return out

    def reference(self,e1,e3,t,mue,mum,ntheta=128):
        out=np.zeros((34,2),order="F")
        self.lib.rt_reference(e1,e3,t,mue,mum,ntheta,out)
        return out

    def emab_reference(self,reaction,e,t,mu,baryons,nquad=96,corrections=(1,1,0)):
        value=C.c_double()
        self.lib.rt_emab_reference(reaction,np.array(corrections,dtype=np.int32),e,t,mu,
            np.array(baryons,dtype=np.float64),nquad,C.byref(value))
        return value.value

