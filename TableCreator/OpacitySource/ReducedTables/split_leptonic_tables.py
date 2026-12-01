"""Lossless packaging of the completed leptonic source tables by process.

No quadrature, regridding, interpolation, or derivatives are performed.
HDF5 values have explicit (chemical coordinate, temperature, E2, E1, component)
shape. The last index enumerates stored quantities, not a thermodynamic axis.
"""
from pathlib import Path
import argparse,hashlib,json
import h5py
import numpy as np

def split(source,destination):
 destination.mkdir(parents=True,exist_ok=True)
 groups={'wl-Op-SFHo-15-25-50-E40-NLS.h5':[('NES',4),('NMS',8)],'wl-Op-SFHo-15-25-50-E40-LF.h5':[('LFE',12),('LFC',13)],'wl-Op-SFHo-15-25-50-E40-IMD.h5':[('IMD',14)]}
 names=['LogEnergy1','LogEnergy2','LogTemperature','ShiftedDegeneracy']
 result=[]
 with h5py.File(source,'r') as f:
  shapes=f['Shape'][:].reshape(16,4);fields=f['Fields'][:];offset=f['DataOffset'][:];axis_offset=f['AxisOffset'][:].reshape(16,4);axes=f['Axes'][:]
  for filename,processes in groups.items():
   path=destination/filename
   if path.exists():raise FileExistsError(path)
   with h5py.File(path,'w') as out:
    out['Version']=np.array([3],np.int32);out['Constants']=f['Constants'][:]
    physics=out.create_group('Physics');f.copy('Physics/Constants',physics,name='Constants')
    for key in ['EOS_SHA256','EnergyTable_SHA256']:
     f.copy('Physics/'+key,physics,name=key)
    generation=physics.create_group('Generation')
    for key in ['AngularQuadratureOrder','FugacityTerms','Parameters']:
     f.copy('Physics/Generation/'+key,generation,name=key)
    out.attrs['SourceFile']=str(source.resolve());out.attrs['Representation']='process-separated reduced leptonic source data'
    out.attrs['ValueOrder']='ShiftedDegeneracy,LogTemperature,LogEnergy2,LogEnergy1,Component'
    tables=out.create_group('Tables')
    for name,slot in processes:
     j=slot-1;n1,n2,nt,nh=map(int,shapes[j]);nc=int(fields[j]);group=tables.create_group(name)
     group.attrs['Representation']='neutral-current occupation integrals' if slot<12 else 'auxiliary occupation primitives'
     group['Mode']=np.array([f['Mode'][j]],np.int32)
     for k,axisname in enumerate(names):
      a=int(axis_offset[j,k])-1;group[axisname]=axes[a:a+int(shapes[j,k])]
      if axisname=='ShiftedDegeneracy':
       group[axisname].attrs['Symbol']='xi';group[axisname].attrs['Definition']='xi = (u - E_min(E1,E2)) / T';group[axisname].attrs['Units']='dimensionless';group[axisname].attrs['EnergyUnits']='MeV';group[axisname].attrs['Threshold']='Minimum kinematically allowed initial charged-lepton total energy, including rest mass'
     value=group.create_dataset('Values',shape=(nh,nt,n2,n1,nc),dtype='<f8')
     value.attrs['AxisOrder']=out.attrs['ValueOrder']
     value.attrs['Components']=('number_A,number_B,number_C,transport_A,transport_B,transport_C' if slot<12 else 'occupation_integral,transport_integral')
     first=int(offset[j])-1;plane=nt*n2*n1*nc;hash_in=hashlib.sha256()
     for h in range(nh):
      block=f['Values'][first+h*plane:first+(h+1)*plane];hash_in.update(block.tobytes());value[h]=block.reshape(nt,n2,n1,nc)
     digest=hash_in.hexdigest();value.attrs['SHA256_C_order']=digest
     # Re-read every value to establish a lossless split, not an interpolation gate.
     hash_out=hashlib.sha256()
     for h in range(nh):hash_out.update(value[h].tobytes())
     assert hash_out.hexdigest()==digest,(name,'data changed')
     result.append({'process':name,'file':filename,'shape':list(value.shape),'bytes':value.size*8,'sha256':digest,'all_values_bitwise_preserved':True})
    out.flush()
  (destination/'split_validation.json').write_text(json.dumps({'source':str(source.resolve()),'scope':'every stored binary64 value preserved; no interpolation or physics accuracy claim','tables':result},indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('source',type=Path);parser.add_argument('destination',type=Path);args=parser.parse_args();split(args.source,args.destination)
