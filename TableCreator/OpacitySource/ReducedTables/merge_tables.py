#!/usr/bin/env python3
"""Merge independent producer jobs without loading all coefficient data.

Inputs may select slots, e.g. emab.h5:1-3 leptons.h5:4-14. Duplicate slots,
incompatible physical constants/corrections, and different baryonic EOS
probes are rejected. The output is atomically published.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import tempfile
import h5py
import numpy as np

def selection(text):
    parts=text.rsplit(":",1)
    slots=set(range(1,17))
    if len(parts)==2 and re.fullmatch(r"[0-9,-]+",parts[1]):
        slots=set()
        for piece in parts[1].split(","):
            bounds=piece.split("-")
            a=int(bounds[0]);b=int(bounds[-1])
            slots.update(range(a,b+1))
        text=parts[0]
    if not slots<=set(range(1,17)):raise ValueError(("invalid slots",slots))
    return Path(text),slots

def merge(output,inputs):
    output=Path(output)
    owners={};constants=None;corrections=None;probes=None;probe_rows={};eos_hash=None
    sources=[]
    for text in inputs:
        path,slots=selection(text)
        with h5py.File(path,"r") as f:
            if f["Version"][0]!=2:raise ValueError(("unsupported version",path))
            c=f["Constants"][...]
            if constants is None:constants=c
            elif not np.array_equal(c,constants):raise ValueError(("incompatible constants",path))
            shape=f["Shape"][...].reshape(4,16,order="F")
            axis_offsets=f["AxisOffset"][...].reshape(4,16,order="F")
            fields=f["Fields"][...];offsets=f["DataOffset"][...]
            has_emab=False
            for slot in sorted(slots):
                j=slot-1
                if fields[j]==0:continue
                if slot in owners:raise ValueError(("duplicate slot",slot,path,owners[slot]["path"]))
                n=int(fields[j])*int(np.prod(shape[:,j],dtype=np.int64))
                axes=[f["Axes"][int(axis_offsets[k,j])-1:int(axis_offsets[k,j])-1+int(shape[k,j])]
                      for k in range(4)]
                owners[slot]=dict(path=path,shape=shape[:,j],fields=int(fields[j]),
                    mode=int(f["Mode"][j]),exact=int(f["ExactAxes"][j]),axes=axes,
                    offset=int(offsets[j])-1,n=n,error=float(f["RelativeError"][j]))
                has_emab|=slot<=3
            if has_emab:
                cc=f["EmAbCorrections"][...]
                pp=(f["EOSArguments"][...],f["EOSValues"][...])
                provenance=json.loads(f.attrs['provenance'])
                fingerprint=provenance.get('eos_sha256')
                if fingerprint is None:raise ValueError(("missing EmAb EOS fingerprint",path))
                if eos_hash is None:eos_hash=fingerprint
                elif fingerprint!=eos_hash:raise ValueError(("incompatible EmAb EOS fingerprints",path))
                if corrections is None:corrections=cc
                elif not np.array_equal(cc,corrections):raise ValueError(("incompatible EmAb corrections",path))
                if pp[0].size%3 or pp[1].size!=2*pp[0].size:raise ValueError(("invalid EOS probes",path))
                for arg,value in zip(pp[0].reshape(-1,3),pp[1].reshape(-1,6)):
                    key=tuple(arg)
                    if key in probe_rows and not np.array_equal(value,probe_rows[key]):
                        raise ValueError(("conflicting EOS probe",path,key))
                    probe_rows[key]=value
            sources.append(dict(path=str(path.resolve()),slots=sorted(slots),
                                provenance=str(f.attrs.get("provenance",""))))
    if not owners:raise ValueError("No selected tables")
    if probe_rows:
        probes=(np.array(list(probe_rows)).ravel(),np.array(list(probe_rows.values())).ravel())
    shapes=np.zeros((4,16),np.int32,order="F");ao=shapes.copy()
    fields=np.zeros(16,np.int32);modes=fields.copy();exact=fields.copy()
    offsets=np.zeros(16,np.int64);errors=np.full(16,1e100)
    all_axes=[];na=0;nv=0
    for slot,o in sorted(owners.items()):
        j=slot-1
        shapes[:,j]=o["shape"];fields[j]=o["fields"];modes[j]=o["mode"];exact[j]=o["exact"]
        errors[j]=o["error"];offsets[j]=nv+1;nv+=o["n"]
        for k,axis in enumerate(o["axes"]):
            ao[k,j]=na+1;na+=len(axis);all_axes.append(axis)
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent,suffix=".h5",delete=False) as f:
        temporary=Path(f.name)
    try:
        with h5py.File(temporary,"w") as f:
            for name,value in dict(Version=np.array([2],np.int32),Shape=shapes.ravel(order="F"),
                Fields=fields,Mode=modes,ExactAxes=exact,AxisOffset=ao.ravel(order="F"),DataOffset=offsets,
                RelativeError=errors,Constants=constants,Axes=np.concatenate(all_axes),
                EmAbCorrections=np.array([1,1,0],np.int32) if corrections is None else corrections,
                EOSArguments=np.empty(0) if probes is None else probes[0],
                EOSValues=np.empty(0) if probes is None else probes[1]).items():
                f.create_dataset(name,data=value)
            data=f.create_dataset("Values",shape=(nv,),dtype=np.float64)
            digest=hashlib.sha256()
            for slot,o in sorted(owners.items()):
                dst=int(offsets[slot-1])-1
                with h5py.File(o["path"],"r") as source:
                    for first in range(0,o["n"],1<<20):
                        n=min(1<<20,o["n"]-first)
                        values=source["Values"][o["offset"]+first:o["offset"]+first+n]
                        data[dst+first:dst+first+n]=values
                        digest.update(values.tobytes())
            f.attrs["provenance"]=json.dumps(dict(merged_from=sources,eos_sha256=eos_hash),sort_keys=True)
            f.attrs["values_sha256"]=digest.hexdigest()
            f.attrs["validation"]="Retains sampled producer errors; no new interpolation or resampling."
        os.replace(temporary,output)
    finally:
        if temporary.exists():temporary.unlink()

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--output",required=True)
    p.add_argument("inputs",nargs="+")
    a=p.parse_args()
    merge(a.output,a.inputs)
