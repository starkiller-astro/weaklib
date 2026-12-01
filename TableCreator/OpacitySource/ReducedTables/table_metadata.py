"""EOS-grid access and production-file physics metadata."""
from pathlib import Path
import json,math
import h5py
import numpy as np

def write_physics_metadata(f,corrections,constants,provenance):
    """Human-readable physics selections alongside the compact runtime header."""
    strings=h5py.string_dtype('utf-8')
    p=f.require_group('Physics');p.create_dataset('MetadataVersion',data=np.array([1],np.int32))
    cc=p.require_group('EmAb')
    active=[i+1 for i,v in enumerate(f['Fields'][...]) if v]
    has_emab=any(i<=3 for i in active)
    cc.create_dataset('Enabled',data=np.array([int(has_emab)],np.int32))
    for name,value in zip(['WeakMagnetism','Pseudoscalar','FormFactors'],corrections):
        cc.create_dataset(name,data=np.array([value],np.int32))
    cc.create_dataset('Model',data='full-kinematics 2D semileptonic integral; nucleon and charged-lepton blocking retained',dtype=strings)
    cc.create_dataset('PseudoscalarPrescription',data='analytic pole-free interval moments; nonpositive denominators rejected by the source kernel',dtype=strings)
    cc.create_dataset('FormFactorPrescription',data='source-kernel optional form-factor expansion',dtype=strings)
    cc.create_dataset('CoefficientRepresentation',data=('experimental muon-occupation fugacity coefficients; chemical potential applied after interpolation'
        if has_emab else 'absent: this file contains leptonic tables only'),dtype=strings)
    lep=p.require_group('Leptonic')
    lep.create_dataset('Model',data='full finite charged-lepton masses; both Legendre coefficients; blocking retained',dtype=strings)
    lep.create_dataset('Processes',data='NES,NMS,LFE,LFC,inverse muon decay,inverse antimuon decay',dtype=strings)
    lep.create_dataset('StoredDerivativeFields',data=np.array([0],np.int32))
    lep.create_dataset('ValueLayout',data='NES/NMS: three invariant current components, each with two positive angular combinations; LFE/LFC/IMD: two positive primitive values each',dtype=strings)
    lep.create_dataset('ActiveSlots',data=np.array([i for i in active if i>=4],np.int32))
    const=p.require_group('Constants')
    names=['ElectronRestEnergy','MuonRestEnergy','HbarC','FermiConstant','Vud','SinSquaredThetaW',
           'VectorCoupling','AxialCoupling','ProtonRestEnergy','NeutronRestEnergy','PionRestEnergy',
           'AxialFormFactorMass','VectorFormFactorMass','ProtonMagneticMoment','NeutronMagneticMoment',
           'BoltzmannConstantMeV','MeVToErg','SpeedOfLight','AtomicMassUnit','Pi']
    v=np.array(provenance.get('physics_constants',constants))
    const.create_dataset('Names',data=np.array(names[:len(v)],dtype=strings))
    const.create_dataset('Values',data=v)
    units=['MeV','MeV','MeV cm','MeV^-2','1','1','1','1','MeV','MeV','MeV',
           'MeV','MeV','1','1','MeV K^-1','erg MeV^-1','cm s^-1','g','1']
    const.create_dataset('Units',data=np.array(units[:len(v)],dtype=strings))
    plan=provenance.get('production_plan',{})
    for name,key in [('EOS_SHA256','eos_sha256'),('EnergyTable_SHA256','energy_table_sha256')]:
        value=plan.get(key,provenance.get(key))
        if value:p.create_dataset(name,data=value,dtype=strings)
    source=plan.get('native_sources',provenance.get('native_sources',{}))
    p.create_dataset('SourceFingerprints',data=json.dumps(source,sort_keys=True),dtype=strings)
    generation=p.require_group('Generation')
    for name,key in [('AngularQuadratureOrder','angular_order'),('EmAbQuadratureOrder','emab_order'),('FugacityTerms','terms')]:
        if key in plan:generation.create_dataset(name,data=np.array([plan[key]],np.int32))
    generation.create_dataset('Parameters',data=json.dumps(provenance,sort_keys=True),dtype=strings)


class BaryonEOS:
    names=["Neutron Chemical Potential","Proton Chemical Potential",
           "Neutron Effective Mass","Proton Effective Mass",
           "Neutron Vector Self Energy","Proton Vector Self Energy"]
    def __init__(self,path,native):
        self.path=Path(path)
        self.native=native
        with h5py.File(path,"r") as f:
            rho=f["ThermoState/Density"][...]
            temp=f["ThermoState/Temperature"][...]
            units=[s.decode().strip() for s in f["ThermoState/Units"][...]]
            if units[1]=="K":kelvin=temp.copy();temp=temp*native.kmev
            elif units[1]=="MeV":kelvin=temp/native.kmev
            else:raise ValueError(("EOS temperature units",units))
            yp=f["ThermoState/Proton Fraction"][...]
            names=[s.decode().strip() for s in f["DependentVariables/Names"][...]]
            offsets=f["DependentVariables/Offsets"][...]
            fields=np.stack([f["DependentVariables/"+s][...] for s in self.names],axis=-1)
            self.offset=np.array([offsets[names.index(s)] for s in self.names])
        self.axes=(yp,np.log(temp),np.log(rho))
        self.native_axes=(np.array(rho,order="F"),np.array(kelvin,order="F"),np.array(yp,order="F"))
        self.fields=np.array(fields.transpose(2,1,0,3),order="F")
    def __call__(self,rho,t,yp):
        point=(yp,math.log(t),math.log(rho))
        for a,x in zip(self.axes,point):
            if x<a[0] or x>a[-1]:raise ValueError(("outside baryon EOS",rho,t,yp))
        return self.native.baryons(rho,t,yp,self.native_axes,self.fields,self.offset)


