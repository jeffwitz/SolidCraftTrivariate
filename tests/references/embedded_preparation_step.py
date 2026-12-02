#!/usr/bin/env python3
"""Independent OCCT readback of source/prepared plate STEP exports.

Run the prepared_plate_exports_real_step_and_native_parent_evidence Rust test
first. Reuse the established independent raw STEP pole/edge-use, Gauss/Kronrod,
closed-shell and analytic material probes; no native preparation math is used.
"""
import argparse
import hashlib
import json
from pathlib import Path
import OCP
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
import multiblock_step_oracle as independent


def bounds(path):
    reader=STEPControl_Reader()
    assert reader.ReadFile(str(path))==IFSelect_RetDone
    assert reader.TransferRoots()==1
    box=Bnd_Box()
    BRepBndLib.AddOptimal_s(reader.OneShape(),box,False,False)
    xmin,ymin,zmin,xmax,ymax,zmax=box.Get()
    actual=[xmin,xmax,ymin,ymax,zmin,zmax]
    expected=[0,40,0,40,0,12]
    assert all(abs(a-b)<=1e-6 for a,b in zip(actual,expected)),actual
    return actual


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--repeats',type=int,default=3)
    args=parser.parse_args()
    assert args.repeats>0
    result={'ocp_version':OCP.__version__,'scope':'independent source/prepared STEP readback',
            'analytic_volume_mm3':independent.SOURCE_VOLUME,'states':[]}
    for repeat in range(args.repeats):
        for state in ['source','prepared']:
            record=independent.check(args.directory,state)
            path=args.directory/(state+'.step')
            record.update(state=state,repeat=repeat,bounds_mm=bounds(path),
                          step_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
            result['states'].append(record)
    output=args.directory/'ocp-verification.json'
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'states_checked':len(result['states']),'all_valid_closed':True,
                      'maximum_volume_error_mm3':max(r['absolute_volume_error_mm3'] for r in result['states'])}))


if __name__=='__main__':main()
