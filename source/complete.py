# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Seal, reopen and validate the full bilateral wrist and hand package."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from struct import unpack_from
import sys

import author as m
import physical as g
import semantics as s

A=m.A
C=m.CANON
X=C/"export"
PRIMARY=C/(m.SLUG+".hmc")
STRICT=C/"strict"/PRIMARY.name
LEAF=X/(m.SLUG+".10d")
FIELD=LEAF.with_suffix(".sdfb")
PREVIEW=C/"preview"


def run(args,log=None):
    return m.W.native(C,args,log)


def bank_files():
    bank={}
    for name in ("whole",*m.REGIONS):
        root=g.source_run(name)/("field-"+name)
        export=root/"export"
        assert export.is_dir()
        for file in sorted(export.rglob("*")):
            if file.is_file():
                key=file.relative_to(export).as_posix()
                assert key not in bank
                bank[key]=file
        bank["authoring/"+name+".vibe"]=root/"source.vibe"
    geometry=m.RUN/"geometry"
    bank["authoring/gross-reference.vibe"]=geometry/"source.vibe"
    for path in sorted((geometry/"export").glob("*.10d")):
        if path.stem!="whole":
            bank["regions/"+path.name]=path
    motion=m.HERE/"native-motion/motion"
    for path in sorted((motion/"export/motion").glob("*.10d")):
        bank["motion/"+path.name]=path
    assert sum(k.startswith("motion/") for k in bank)==4
    bank["authoring/index-pip-pose.vibe"]=motion/"source.vibe"
    for key in ("element.n3","element.q42",m.SLUG+".q42","element.shacl.ttl","element.shex",
                "partonomy-rules.n3","rights/authorship.n3","manifest.q42.yaml","species.md",
                "source-register.json","semantic-parity.json"):
        bank[key]=C/key
    for key in ("author.py","semantics.py","complete.py","physical.py","motion.py","native_cap_audit.py"):
        bank["authoring/"+key]=m.HERE/key
    return bank


def pack():
    bank=bank_files()
    files=[]
    inputs=[]
    for i,(key,path) in enumerate(bank.items()):
        kind=path.suffix[1:]
        kind="text" if kind in ("shex","md","py") else kind
        inputs.extend(["--input",f"source-{i}",kind,path])
        files.append(f'{{key:"{key}",kind:"{kind}",input:"source-{i}"}}')
    A.write_text(C/"repack.vibe",A.HEADER.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(files)+"\n]};\n")
    A.write_text(C/"source.vibe",(m.RUN/"field-whole/source.vibe").read_text(encoding="utf-8"))
    if not PRIMARY.exists():
        run(["produce","--profile","files","--quality-profile","production16","--source",C/"repack.vibe",
             "--out",PRIMARY,"--export-dir",X,*inputs],C/"produce.log")
    A.write_json(C/"hmc-member-evidence.json",{**A.RIGHTS_JSON,"members":A.verify_hmc_members(PRIMARY,X,bank)})


def validate():
    _,_,lo,hi=A.mesh_sections(LEAF)
    fields={"height_or_length_m":(hi[1]-lo[1],"Derived"),"body_mass_kg":(None,"Unknown"),
            "cortical_bmd_g_cm3":(None,"Unknown"),"kinematic_solver_regime":("Native wrist axes and passive, anatomically registered digital hinge witness","ModelAssumption"),
            "joint_swing_twist_limits":([.45,.45,0,0],"ModelAssumption"),"musculotendon_actuation_pathways":(None,"Unknown"),
            "multiscale_strata_l0_l6":(["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived")}
    parameter=[{"name":k,"value":v,"claim_basis":b} for k,(v,b) in fields.items()]
    parameter.append({"name":"histological_boundary_description","value":"Registered radiocarpal and distinct midcarpal and thumb saddle synovial spaces, with a transverse carpal ligament roof over preserved flexor tendons and median nerve",
                      "claim_basis":"Described","references":[{"source_id":u,"kind":"bookmark_iri","observation_method":"Human anatomical source"} for u,_ in s.LITERATURE]})
    loci=[]
    for i,kind in enumerate(m.KINDS[:3]):
        path,_,_=g.source(f"left-{kind}"+("-interface" if i==0 else ""))
        data=path.read_bytes()
        table,count=unpack_from("<II",data,56)
        offset=next(unpack_from("<I",data,table+24*j+4)[0] for j in range(count) if data[table+24*j]==24)
        loci.append({"node_id":m.CAVITIES[i],"shape":"AnatomicalCavity","did":m.CAVITIES[i],
                    "stream_state":"LoadedHmcPayload","sdf_buffer_offset":offset,"ten_d_vector_ref":"outputs/"+path.name})
    args={"subject_class":"HumanAnatomy","asset_10d_path":str(LEAF),"fields":parameter,"shex_nodes":loci,
          "data_ttl":(C/"element.n3").read_text(encoding="utf-8"),"shapes_ttl":(C/"element.shacl.ttl").read_text(encoding="utf-8")}
    calls=[{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2024-11-05","capabilities":{},
           "clientInfo":{"name":m.PRODUCER,"version":"1"}}},{"jsonrpc":"2.0","method":"notifications/initialized"},
           {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":args}}]
    proc=A.subprocess.run([str(A.SYNTH),"mcp"],cwd=m.HERE,
        env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=str(m.HERE)),
        input="\n".join(map(json.dumps,calls))+"\n",capture_output=True,encoding="utf-8",check=True,timeout=260)
    raw=next(j for line in proc.stdout.splitlines() if line.startswith("{") and (j:=json.loads(line)).get("id")==2)
    result=raw["result"]
    verdict=result.get("structuredContent") or json.loads(result["content"][0]["text"])
    A.write_json(C/"model-validation.json",{**A.RIGHTS_JSON,"response":raw})
    A.write_json(C/"parameter-ledger.json",{**A.RIGHTS_JSON,"fields":parameter,"shexNodes":loci})
    assert verdict["status"]=="pass",verdict


def previews():
    if not PREVIEW.exists():
        run(["preview","--asset",LEAF,"--out",PREVIEW,"--hmc",PRIMARY,"--asset-key","outputs/"+LEAF.name],C/"preview.log")
    container=C/"supplementary"
    container.mkdir(exist_ok=True)
    for region in ("left_side","right_side"):
        out=container/region
        if not out.exists():
            run(["preview","--asset",X/"regions"/(region+".10d"),"--out",out],container/(region+".log"))


def strict():
    STRICT.parent.mkdir(exist_ok=True)
    if not STRICT.exists():
        run(["produce","--reopen",PRIMARY,"--out",STRICT,"--export-dir",STRICT.parent/"export"],C/"reopen.log")
    assert A.sha(STRICT)==A.sha(PRIMARY)


def verify():
    result=json.loads(run(["verify-outputs",X]).stdout)
    assert result["overall_technical_status"]=="pass",result
    A.write_json(C/"verify-native.json",{**A.RIGHTS_JSON,**result})


if __name__=="__main__":
    if "pack" in sys.argv:
        pack()
    if "checks" in sys.argv:
        with ThreadPoolExecutor(max_workers=4) as pool:
            for task in [pool.submit(job) for job in (previews,strict,verify,validate)]:
                task.result()
