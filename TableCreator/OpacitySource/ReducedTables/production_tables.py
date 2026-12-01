#!/usr/bin/env python3
"""Build the complete EOS-grid tables as restartable, independent CPU jobs.

No interpolation-error acceptance threshold is imposed. Every grid node is
computed; sampled quadrature and interpolation errors are separate reports.
"""
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import time

import h5py
import numpy as np
from native import Native
from table_metadata import BaryonEOS,write_physics_metadata

HERE=Path(__file__).resolve().parent

def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for b in iter(lambda:stream.read(8<<20),b''):h.update(b)
    return h.hexdigest()

def save_json(path,data):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');os.replace(tmp,path)

def prepare(a):
    work=Path(a.work_dir).resolve();work.mkdir(parents=True,exist_ok=True)
    if (work/'plan.json').exists():raise ValueError('Plan already exists; use it to resume or select a new work directory')
    n=Native(a.native_library)
    if a.include_emab and a.terms is None:raise ValueError('Experimental EmAb generation requires an explicit coefficient count')
    with h5py.File(a.eos) as f:
        rho=f['ThermoState/Density'][...];kelvin=f['ThermoState/Temperature'][...]
        units=[s.decode().strip() for s in f['ThermoState/Units'][...]]
        if units[1]!='K':raise ValueError(('EOS temperature units',units))
        t=kelvin*n.kmev;yp=f['ThermoState/Proton Fraction'][...]
    with h5py.File(a.energy_table) as f:
        e=f['EnergyGrid/Values'][...];positive_eta=f['EtaGrid/Values'][...]
    if len(e)!=40:raise ValueError(('Expected the requested weaklib E40 grid',len(e)))
    # Only the new chemical coordinate receives its own grid. All EOS axes
    # are copied verbatim and keep their native number of nodes/extents.
    extension=[];ratio=positive_eta[-1]/positive_eta[-2];last=positive_eta[-1]
    while last<8192.:
        last=min(last*ratio,8192.);extension.append(last)
    xi=np.unique(np.r_[-32.,-24.,-16.,-12.,-10.,np.arange(-8.,.000001,.5),positive_eta,extension])
    # The positive query bound follows from E_min>=m_initial and
    # E_min>=m_final-omega, also for the second bath's shifted argument.
    masses=[n.constants[0],n.constants[1]]
    pf=n.constants[2]*(3.*math.pi**2*rho[-1]*6.02214076e23*a.max_abs_fraction)**(1./3.)
    mu0=[math.hypot(pf,m) for m in masses]
    kinetic=[(v-m)/t[0] for v,m in zip(mu0,masses)]
    if max(kinetic)>=xi[-1]:raise ValueError(('Chemical grid does not cover the specified fraction bound',kinetic,xi[-1]))
    # The EOS stores log10(value+offset). Decode exact corners once; a
    # native interpolation check below verifies this against its public API.
    max_corner=0.;probes=[];b=None
    if a.include_emab:
        eos=BaryonEOS(a.eos,n);b=10.**eos.fields-eos.offset
        for ir,it,iy in [(0,0,0),(len(rho)-1,len(t)-1,len(yp)-1),(len(rho)//2,len(t)//2,len(yp)//2)]:
            ref=eos(float(rho[ir]),float(t[it]),float(yp[iy]));v=b[ir,it,iy]
            max_corner=max(max_corner,float(np.max(abs(v-ref)/np.maximum(abs(ref),1.))))
        if max_corner>2e-12:raise ValueError(('EOS corner decoding mismatch',max_corner))
        for ir,it,iy in itertools.product([0,len(rho)//2,len(rho)-1],[0,len(t)//2,len(t)-1],[0,len(yp)//2,len(yp)-1]):
            probes.append([float(rho[ir]),float(t[it]),float(yp[iy]),*b[ir,it,iy].tolist()])
    manifest=json.loads(Path(a.native_library).with_name('manifest.json').read_text())
    slots=([1,2,3] if a.include_emab else [])+[4,8,12,13,14]
    plan=dict(version=2,slots=slots,eos_sha256=digest(a.eos),energy_table_sha256=digest(a.energy_table),
        native_sources=manifest['sources'],constants=n.constants.tolist(),physics_constants=n.physics_constants.tolist(),kmev=n.kmev,
        corrections=list(map(int,a.corrections.split(','))),terms=a.terms if a.include_emab else 0,
        angular_order=a.angular_order,emab_order=a.emab_order,quadrature_reference_factor=2,
        source_eos=str(Path(a.eos).resolve()),source_energy_table=str(Path(a.energy_table).resolve()),
        axes=dict(energy=e.tolist(),density=rho.tolist(),temperature=t.tolist(),
                  temperature_kelvin=kelvin.tolist(),proton_fraction=yp.tolist(),xi=xi.tolist()),
        chemical_coverage=dict(max_abs_fraction=a.max_abs_fraction,mu_zero_temperature_bound=mu0,
             eta_total_bound=[v/t[0] for v in mu0],xi_upper_bound=kinetic,
             negative_continuation='canonical dilute limit below xi=-32; no occupation floor'),
        eos_corner_native_max_relative_error=max_corner,eos_probes=probes,jobs=[])
    if len(plan['corrections'])!=3 or any(v not in [0,1] for v in plan['corrections']):raise ValueError('Three correction flags must be 0 or 1')
    for slot in slots:
        count=len(rho) if slot<=3 else len(t);block=a.density_block if slot<=3 else a.temperature_block
        for start in range(0,count,block):
            plan['jobs'].append(dict(id=len(plan['jobs']),slot=slot,start=start,stop=min(start+block,count),axis=1 if slot<=3 else 2))
    nlepton=18*len(e)**2*len(t)*len(xi)
    nemab=3*pterms*len(e)*len(rho)*len(t)*len(yp) if (pterms:=plan['terms']) else 0
    plan['storage']=dict(source_bytes=8*(nlepton+nemab),
        aligned32_bytes=8*(nlepton*(32/len(e))**2+nemab*32/len(e)),
        note='Double precision. One host table allocation per MPI rank, one device copy per offloaded rank. Shards plus assembled output require approximately twice source storage.')
    plan['fingerprint']=hashlib.sha256(json.dumps(plan,sort_keys=True).encode()).hexdigest()
    with h5py.File(work/'inputs.h5','w') as f:
        if b is not None:f['Baryons']=b.transpose(2,1,0,3)
        f.attrs['plan_fingerprint']=plan['fingerprint']
    save_json(work/'plan.json',plan)
    (work/'shards').mkdir();(work/'logs').mkdir()
    print(json.dumps(dict(jobs=len(plan['jobs']),shapes={k:len(v) for k,v in plan['axes'].items()},
        coverage=plan['chemical_coverage'],storage=plan['storage']),indent=2))

def load_plan(path):
    path=Path(path).resolve();p=json.loads(path.read_text())
    return path.parent,p

def shard_path(work,job):return work/'shards'/('job_%05d.h5'%job['id'])

def compatible(path,plan,job):
    if not path.exists():return False
    with h5py.File(path) as f:
        if f.attrs.get('plan_fingerprint')!=plan['fingerprint']:raise ValueError(('Incompatible existing shard',path))
        if json.loads(f.attrs['job'])!=job:raise ValueError(('Job metadata mismatch',path))
        return f.attrs.get('complete',0)==1

def quadrature_report(n,plan,job,values,baryons=None):
    slot=job['slot'];axes=plan['axes'];rng=np.random.default_rng(20261102+job['id'])
    points=[];worst=0.;where=None
    for k in range(8):
        if slot<=3:
            ie=int(rng.integers(len(axes['energy'])));ir=int(rng.integers(job['stop']-job['start']))
            it=int(rng.integers(len(axes['temperature'])));iy=int(rng.integers(len(axes['proton_fraction'])))
            if k<2:ie=k*(len(axes['energy'])-1);it=k*(len(axes['temperature'])-1);iy=k*(len(axes['proton_fraction'])-1)
            ref=n.coefficients(slot,axes['energy'][ie],axes['temperature'][it],baryons[:,ir,it,iy],
                2*plan['emab_order'],plan['terms'],plan['corrections'])
            val=values[:,ie,ir,it,iy];valid=(ref>-.5*np.finfo(float).max)&(val>-.5*np.finfo(float).max)
            mismatch=bool(np.any((ref<=-.5*np.finfo(float).max)!=(val<=-.5*np.finfo(float).max)))
            err=float(np.max(abs(ref[valid]-val[valid]))) if np.any(valid) else 0.
            point=[ie,ir+job['start'],it,iy]
        else:
            ie,je=rng.integers(len(axes['energy']),size=2);it=int(rng.integers(job['stop']-job['start']));ix=int(rng.integers(len(axes['xi'])))
            if k<2:ie=je=k*(len(axes['energy'])-1);it=k*(job['stop']-job['start']-1);ix=k*(len(axes['xi'])-1)
            if slot in [4,8]:ref=n.neutral_basis(slot,axes['energy'][ie],axes['energy'][je],axes['temperature'][it+job['start']],axes['xi'][ix],2*plan['angular_order'])[0]
            else:ref=n.shifted(slot,axes['energy'][ie],axes['energy'][je],axes['temperature'][it+job['start']],axes['xi'][ix],2*plan['angular_order'])[0][0]
            val=values[ie,je,it,ix]
            err=float(max(abs(ref-val)));mismatch=False;point=[int(ie),int(je),it+job['start'],ix]
        if err>worst:worst=err;where=point
        points.append(dict(index=point,max_log_value_difference=err,zero_domain_mismatch=mismatch))
    return dict(kind='quadrature only; identical thermodynamic/spectral nodes',
        reference_order=2*(plan['emab_order'] if slot<=3 else plan['angular_order']),
        max_log_value_difference=worst,worst_index=where,points=points)

def worker(a):
    work,p=load_plan(a.plan);job=p['jobs'][a.task];out=shard_path(work,job)
    if compatible(out,p,job):print('already complete',out,flush=True);return
    n=Native(a.native_library);n.threads(a.threads)
    manifest=json.loads(Path(a.native_library).with_name('manifest.json').read_text())
    if manifest['sources']!=p['native_sources']:raise ValueError('Native physics source hashes differ from the prepared plan')
    if not np.array_equal(n.constants,p['constants']):raise ValueError('Native constants differ from plan')
    axes=p['axes'];start=job['start'];stop=job['stop'];slot=job['slot'];begin=time.monotonic();b=None
    if slot<=3:
        with h5py.File(work/'inputs.h5') as f:
            if f.attrs['plan_fingerprint']!=p['fingerprint']:raise ValueError('EOS input fingerprint mismatch')
            b=f['Baryons'][:,:,start:stop,:].transpose(3,2,1,0)
        v=n.generate_emab(slot,axes['energy'],axes['temperature'],b,p['emab_order'],p['terms'],p['corrections'])
        disk=v.transpose(4,3,2,1,0)
    else:
        v=n.generate_shifted(slot,axes['energy'],axes['temperature'][start:stop],axes['xi'],p['angular_order'])
        disk=v.transpose(3,2,1,0,4)
    if np.any(~np.isfinite(disk)):raise ValueError(('Nonfinite coefficient',job))
    report=quadrature_report(n,p,job,v,b)
    report.update(job=job,wall_seconds=time.monotonic()-begin,native_sha256=digest(a.native_library))
    tmp=out.with_suffix('.partial.h5')
    with h5py.File(tmp,'w') as f:
        f.create_dataset('Values',data=disk,chunks=True,fletcher32=True)
        f.attrs['plan_fingerprint']=p['fingerprint'];f.attrs['job']=json.dumps(job)
        f.attrs['report']=json.dumps(report);f.attrs['complete']=1
    os.replace(tmp,out);save_json(out.with_suffix('.json'),report)
    print(json.dumps(dict(completed=job,wall_seconds=report['wall_seconds'],quadrature=report['max_log_value_difference'])),flush=True)

def run(a):
    work,p=load_plan(a.plan)
    rank=int(os.environ.get('SLURM_PROCID','0'));size=int(os.environ.get('SLURM_NTASKS','1'))
    failures=[]
    for job in p['jobs'][rank::size]:
        if compatible(shard_path(work,job),p,job):continue
        cmd=[sys.executable,str(HERE/'production_tables.py'),'worker','--plan',str(Path(a.plan).resolve()),
             '--native-library',str(Path(a.native_library).resolve()),'--task',str(job['id']),'--threads',str(a.threads)]
        with (work/'logs'/('job_%05d.log'%job['id'])).open('w') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
        if r.returncode:failures.append(job['id'])
    save_json(work/('rank_%05d.json'%rank),dict(rank=rank,size=size,failures=failures))
    if failures:raise RuntimeError(('Failed tasks; see per-task logs',failures))

def assemble(a):
    work,p=load_plan(a.plan)
    missing=[j['id'] for j in p['jobs'] if not compatible(shard_path(work,j),p,j)]
    if missing:raise ValueError(('Incomplete production jobs',missing))
    ax=p['axes'];ee=np.log(ax['energy']);tt=np.log(ax['temperature'])
    shapes=np.zeros((4,16),np.int32,order='F');fields=np.zeros(16,np.int32);modes=fields.copy();exact=fields.copy()
    ao=shapes.copy();offsets=np.zeros(16,np.int64);allaxes=[];na=nv=0
    slots=p['slots']
    for slot in slots:
        axes=[ee,np.log(ax['density']),tt,np.array(ax['proton_fraction'])] if slot<=3 else [ee,ee,tt,np.array(ax['xi'])]
        i=slot-1;shapes[:,i]=list(map(len,axes));fields[i]=p['terms'] if slot<=3 else 6 if slot in [4,8] else 2
        modes[i]=1 if slot<=3 else 4 if slot in [4,8] else 3;exact[i]=1 if slot<=3 else 3;offsets[i]=nv+1
        nv+=int(fields[i])*math.prod(shapes[:,i].tolist())
        for k,v in enumerate(axes):ao[k,i]=na+1;na+=len(v);allaxes.append(v)
    out=Path(a.output).resolve();out.parent.mkdir(parents=True,exist_ok=True)
    tmp=out.with_suffix(out.suffix+'.partial');reports=[];values_digest=hashlib.sha256()
    with h5py.File(tmp,'w') as f:
        probes=np.array(p['eos_probes']).reshape(-1,9)
        metadata=dict(Version=np.array([2],np.int32),Shape=shapes.ravel(order='F'),Fields=fields,Mode=modes,
            ExactAxes=exact,AxisOffset=ao.ravel(order='F'),DataOffset=offsets,
            RelativeError=np.full(16,1e100),Constants=np.array(p['constants']),EmAbCorrections=np.array(p['corrections'],np.int32),
            Axes=np.concatenate(allaxes),EOSArguments=probes[:,:3].ravel(),EOSValues=probes[:,3:].ravel())
        for k,v in metadata.items():f[k]=v
        dest=f.create_dataset('Values',shape=(nv,),dtype=np.float64)
        for slot in slots:
            i=slot-1;shape=tuple(shapes[::-1,i].tolist())+(int(fields[i]),)
            scratch=work/('assemble_slot%02d.raw'%slot)
            target=np.memmap(scratch,mode='w+',dtype=np.float64,shape=shape)
            for j in [j for j in p['jobs'] if j['slot']==slot]:
                with h5py.File(shard_path(work,j)) as source:
                    values=source['Values'][...]
                    if slot<=3:target[:,:,j['start']:j['stop'],:,:]=values
                    else:target[:,j['start']:j['stop'],:,:,:]=values
                    reports.append(json.loads(source.attrs['report']))
            target.flush();flat=target.reshape(-1);base=int(offsets[i])-1
            for first in range(0,len(flat),1<<21):
                block=np.array(flat[first:first+(1<<21)])
                dest[base+first:base+first+len(block)]=block;values_digest.update(block.tobytes())
            del flat,target;scratch.unlink()
            print('assembled slot',slot,flush=True)
        write_physics_metadata(f,p['corrections'],p['constants'],dict(production_plan=p,physics_constants=p['physics_constants']))
        f.attrs['provenance']=json.dumps(dict(producer='complete-eos-grid-sharded-v1',eos_sha256=p['eos_sha256'],production_plan=p))
        f.attrs['validation']='All source nodes computed; quadrature samples stored. Interpolation errors are diagnostic and separately assessed.'
        f.attrs['values_sha256']=values_digest.hexdigest()
        f.attrs['interpolation_error_status']='not yet measured for this assembled file; RelativeError uses explicit unknown sentinel'
        f.create_dataset('Validation/QuadratureReports',data=json.dumps(reports),dtype=h5py.string_dtype())
    os.replace(tmp,out)
    save_json(out.with_suffix(out.suffix+'.generation.json'),dict(plan_fingerprint=p['fingerprint'],jobs=len(reports),
        quadrature_max_log_difference=max(r['max_log_value_difference'] for r in reports),
        output_bytes=out.stat().st_size,scope='Full grids; quadrature samples do not establish a global interpolation error bound'))

def main():
    parser=argparse.ArgumentParser();sub=parser.add_subparsers(dest='command',required=True)
    q=sub.add_parser('prepare');q.add_argument('--eos',required=True);q.add_argument('--energy-table',required=True)
    q.add_argument('--native-library',required=True);q.add_argument('--work-dir',required=True)
    q.add_argument('--angular-order',type=int,default=128);q.add_argument('--emab-order',type=int,default=128)
    q.add_argument('--include-emab',action='store_true',help='Include the experimental occupation expansion; omitted for leptonic production tables')
    q.add_argument('--terms',type=int,help='Explicit experimental EmAb coefficient count')
    q.add_argument('--corrections',default='1,1,0')
    q.add_argument('--max-abs-fraction',type=float,default=1.);q.add_argument('--temperature-block',type=int,default=3)
    q.add_argument('--density-block',type=int,default=4)
    for name in ['worker','run']:
        q=sub.add_parser(name);q.add_argument('--plan',required=True);q.add_argument('--native-library',required=True)
        q.add_argument('--threads',type=int,default=8)
        if name=='worker':q.add_argument('--task',type=int,required=True)
    q=sub.add_parser('assemble');q.add_argument('--plan',required=True);q.add_argument('--output',required=True)
    a=parser.parse_args();globals()[a.command](a)

if __name__=='__main__':main()
