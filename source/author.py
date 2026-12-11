# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Direct native bilateral articular geometry in the sealed skeletal hand chart."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from importlib.util import module_from_spec,spec_from_file_location
from math import cos,dist,exp,pi,sin,sqrt
import os
from pathlib import Path
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
RUN=HERE/os.environ.get("W79_P3_NATIVE","native-a")
CANON=HERE/"canonical"
PROD=HERE.parent.parent
W59=PROD/"anatomy-wave59/limb-wrist-carpal-r2/author.py"
HIST=Path("C:/github/anatomy/working/medical-atlas/production-wave-78/active-release.json")
MUSC_PATH=PROD/"anatomy-wave77/musc-upper-complete-hand-r3/author.py"
BONE_PATH=PROD/"anatomy-wave77/limb-hand-bones-bilateral-r3/bones.py"


def module(name,path):
    spec=spec_from_file_location(name,path)
    content=module_from_spec(spec)
    spec.loader.exec_module(content)
    return content


def native_path(path):
    resolved=Path(path).absolute()
    if os.name=="nt" and len(str(resolved))>=248 and not str(resolved).startswith("\\\\?\\"):
        return Path("\\\\?\\"+str(resolved))
    return resolved


gold=module("golden_wrist",W59)
soft=module("verified_musc_upper",MUSC_PATH)
osteology=module("verified_hand_bones",BONE_PATH)
A=soft.A
W=soft.W
W.HERE=HERE
JOB="LIMB-HAND-JOINTS"
PRODUCER="w79-p3-limb-hand-joints-bilateral"
ASSET="urn:qualia:anatomy:medical-atlas:limb:adult-reference:female-bilateral-radiocarpal-midcarpal-carpometacarpal-metacarpophalangeal-interphalangeal-and-flexor-retinaculum-carpal-tunnels-skl2:r4"
SLUG=ASSET.split(":")[-2]
SIDES=("right","left")
KINDS=("carpal","radiocarpal","midcarpal","thumb-cmc")
CAVITIES=tuple(ASSET+"#"+s for s in ("bilateral-flexor-retinaculum-carpal-tunnel-lumen","bilateral-radiocarpal-synovial-joint-cavity","bilateral-midcarpal-first-cmc-synovial-cavity"))
WALL=ASSET+"#bilateral-articular-and-retinacular-tissue"
NEUTRAL=ASSET+"#unassigned-multiple-compartments"
CONTENTS=ASSET+"#intact-median-and-nine-flexor-tendon-tissues"
PLANES=(
    ("coronal-bilateral-radiocarpal-midcarpal-mcp",(0,0,1,-.0155)),
    ("axial-bilateral-roofed-carpal-tunnels",(0,1,0,-.073)),
    ("sagittal-radiocarpal-capitate-third-ray",(1,0,0,-.0858)),
)
AXIAL_Y={"carpal":79.,"radiocarpal":30.30,"midcarpal":57.05,"thumb-cmc":85.98}
FLEXOR_KINDS=("fdp","fds")
SOFT_ROOT_Y=73.-112.7
SOFT_ROOT_Z=12.10
SOFT_DEPTH_SCALE=.78
ULNAR_TUNNEL_SHEAR=.28
WRIST_SPAN=(49.5,85.2)
N_TUNNEL=48
CARPALS=osteology.CARPALS


def draft():
    return [A.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']


def xyz(value):
    return "["+",".join(A.fmt(float(v)) for v in value)+"]"


def loft(rows,label,rings,caps=True):
    raw=",".join("["+",".join(map(xyz,ring))+"]" for ring in rings)
    rows.append(A.loft_invoke(label,raw,interpolation="linear",samples=1,caps=caps))
    return label


def paired(rings,side):
    rings_m=[[tuple(v*.001 for v in p) for p in ring] for ring in rings]
    return osteology.paired(rings_m,side)


def merge(rows,key,meshes):
    if key in ("whole","right_side","left_side"):
        rows.append(A.assemble_vibe(key+"_composition",meshes))
        rows.append(f"let {key}={key}_composition.mesh;")
    else:
        rows.extend(A.as_mesh(key,meshes))
    return key


def nested(rows,key,side,outside,inside):
    outer=loft(rows,key+"_external",paired(outside,side))
    inner=loft(rows,key+"_synovial",[ring[::-1] for ring in paired(inside,side)])
    return merge(rows,key,(outer,inner))


def sleeve(rows,key,side,outside,inside):
    a=paired(outside,side)
    b=paired(inside,side)
    exterior=loft(rows,key+"_outer",a,False)
    interior=loft(rows,key+"_inner",[ring[::-1] for ring in b],False)
    proximal=loft(rows,key+"_proximal_rim",[b[0],a[0]],False)
    distal=loft(rows,key+"_distal_rim",[a[-1],b[-1]],False)
    return merge(rows,key,(exterior,interior,proximal,distal))


def anatomical_ring(y,x,z,rx,rz,phase=0,saddle=0.,lobes=.055,count=40):
    ring=[]
    for i in range(count):
        angle=2*pi*i/count
        u,v=cos(angle),sin(angle)
        relief=1+lobes*cos(3*angle+phase)+.026*sin(5*angle+phase)
        ring.append((x+rx*u*relief,y+saddle*(u*u-v*v),z+rz*v*relief))
    return ring


@lru_cache(maxsize=1)
def bones_mm():
    return {name:[[tuple(v*1000 for v in p) for p in ring] for ring in rings]
            for name,rings in osteology.all_bones().items()}


def ring_centre(ring):
    return tuple(sum(p[k] for p in ring)/len(ring) for k in range(3))


def ring_size(ring):
    return tuple(.5*(max(p[k] for p in ring)-min(p[k] for p in ring)) for k in (0,2))


def ring_at(profile,y):
    positions=[ring_centre(r)[1] for r in profile]
    if not positions[0]<=y<=positions[-1]:
        return None
    for n,(a,b) in enumerate(zip(positions,positions[1:])):
        if a<=y<=b:
            return [tuple(l+(r-l)*(y-a)/(b-a) for l,r in zip(p,q)) for p,q in zip(profile[n],profile[n+1])]
    return None


def volar_limit(y,x):
    candidates=[]
    for name in CARPALS:
        ring=ring_at(bones_mm()[name],y)
        if ring is None:
            continue
        for a,b in zip(ring,ring[1:]+ring[:1]):
            if min(a[0],b[0])<x<=max(a[0],b[0]):
                z=a[2]+(b[2]-a[2])*(x-a[0])/(b[0]-a[0])
                candidates.append(z)
    return min(candidates,default=22.5)


def tunnel_rings():
    outside=[]
    inside=[]
    for y,x0,rx in ((49.5,1.8,15.5),(52.,1.65,15.4),(56,.25,15.2),(60.8,-1.2,15.1),(64,-1.4,15.2),(68,-1.7,15.3),(71,-1.90,15.25),
                    (73,-2.1,15.25),(75,-2.1,15.25),(78,-2.15,15.2),(81,-2.5,15.2),(85.2,-3.1,15.35)):
        a,b=[],[]
        for k in range(N_TUNNEL):
            angle=2*pi*k/N_TUNNEL
            u,v=cos(angle),sin(angle)
            dx=(rx+.95)*u
            ulnar_shaping=.73*max(0.,u)**.84
            dz=(8.2*(1-ulnar_shaping) if v>=0 else 11.7)*v
            if v>0:
                dx_to_hook=(x0+dx-9.4)/3.7
                dy_to_hook=(y-73.)/4.8
                dz-=1.64*min(1.,v/.53)*exp(-dx_to_hook**2-dy_to_hook**2)
            # Common rays preserve wall nesting across the two rims.  The ulnar
            # dorsal side drops toward the retained hamate hook.
            shrink=(1.34 if v<0 else 1.08)/sqrt(dx*dx+dz*dz)
            a.append((x0+dx,y,2.72+dz))
            b.append((x0+dx*(1-shrink),y,2.72+dz*(1-shrink)))
        outside.append(a)
        inside.append(b)
    return outside,inside


def soft_station(row):
    u,y,v,rx,rz=row
    return (-u,SOFT_ROOT_Y-y,SOFT_ROOT_Z-SOFT_DEPTH_SCALE*v,rx,SOFT_DEPTH_SCALE*rz)


def flexor_track(kind,i=0):
    source=soft.flexor(kind,i)
    if kind=="fpl":
        proximal=tuple(map(soft_station,soft.clip(source,-86,-126)))
        prefix=[]
        for x,y,z,rx,rz in proximal:
            taper=max(0.,min(1.,(61.-y)/10.))
            prefix.append((x+2.40*taper,y,z-2.13*taper,rx,rz))
        prefix[2:2]=[(-13.20,60.30,3.29714,1.14,.8268)]
        return (*prefix,(-29.1,95.0,5.6,1.1,1.05),(-43,113,4.7,1.03,.96),
                (-54.3,131.6,.8,.97,.78),(-65.8,158.9,1.0,.85,.73),(-76.6,175.2,1.0,.61,.52))
    prefix=tuple(map(soft_station,soft.clip(source,-86,-126)))
    if kind=="fdp":
        prefix=tuple((x,y,z-.53*max(0.,min(1.,(x-1)/3)),rx,rz) for x,y,z,rx,rz in prefix)
        if i==0:
            prefix=tuple((x,y,z-.50,rx,rz) for x,y,z,rx,rz in prefix)
    digit=i+2
    ray=[f"metacarpal-{digit}",f"digit-{digit}-proximal-phalanx",f"digit-{digit}-middle-phalanx",f"digit-{digit}-distal-phalanx"]
    skeleton=bones_mm()
    stations=[]
    for j,name in enumerate(ray):
        rings=skeleton[name]
        if kind=="fds" and j==3:
            break
        indices=(1,3,5,6) if j else (2,3,5,6)
        for k in indices:
            ring=rings[k]
            cx,y,_=ring_centre(ring)
            floor=min(p[2] for p in ring)
            if j==2 and kind=="fds" and k>=5:
                break
            radial=1.09 if kind=="fdp" else .92
            depth=.94 if kind=="fdp" else .79
            if kind=="fds" and j==2 and k==3:
                stations.append((cx-2.28,y,floor-2.18,.61,.51))
                break
            if kind=="fds" and j==2:
                cx-=1.45
            stations.append((cx,y,floor-(2.0 if kind=="fdp" else 4.45),radial,depth))
    return (*prefix,*stations)


def median_track():
    return tuple(map(soft_station,soft.clip(soft.median(),-86,-133)))


def radial_bursa():
    stations=tuple(map(soft_station,soft.clip(soft.house("radial"),-100,-123)))
    return stations


def common_bursa():
    stations=tuple(map(soft_station,soft.clip(soft.house("carpal"),-100,-123)))
    return tuple((x,y,z-.21,rx,rz-.73) for x,y,z,rx,rz in stations)


def rigid_tendon_rings(stations,count=20,padding=0.):
    rings=[]
    for x,y,z,rx,rz in stations:
        source=anatomical_ring(y,x,z,rx+padding,rz+padding,count=count,lobes=0.)
        factor=max(0.,min(1.,(100-y)/12))
        rings.append([(u,v,w-ULNAR_TUNNEL_SHEAR*factor*max(0.,u-1.0)) for u,v,w in source])
    return rings


@lru_cache(maxsize=1)
def articular_profiles():
    source=bones_mm()
    profiles={
        "radiocarpal":(30.30,-2.65,20.30,20.5,8.0,1.07,.16),
        "midcarpal":(57.05,4.65,21.55,15.7,7.9,1.17,.24),
        "thumb-cmc":(85.98,-31.35,16.35,5.55,4.7,.73,.19),
    }
    fore={2:"trapezoid",3:"capitate",4:"hamate",5:"hamate"}
    for digit in range(2,6):
        head=source[f"metacarpal-{digit}"][0]
        x,y,z=ring_centre(head)
        distal=max(point[1] for point in source[fore[digit]][-1])
        lo=max(distal,y-2.8)
        rx,rz=ring_size(head)
        profiles[f"common-cmc-{digit}"]=((lo+y)*.5,x,z,rx+.50,rz+.45,(y-lo)*.41,.04)
    for digit in range(1,6):
        names=[f"metacarpal-{digit}",f"digit-{digit}-proximal-phalanx"]
        if digit!=1:
            names.append(f"digit-{digit}-middle-phalanx")
        names.append(f"digit-{digit}-distal-phalanx")
        segments=("mcp","thumb-ip") if digit==1 else ("mcp","pip","dip")
        for kind,proximal,distal in zip(segments,names,names[1:]):
            a,b=source[proximal][-1],source[distal][0]
            ax,_,az=ring_centre(a)
            bx,_,bz=ring_centre(b)
            low=max(p[1] for p in a)
            high=min(p[1] for p in b)
            size=tuple(max(p,q) for p,q in zip(ring_size(a),ring_size(b)))
            profiles[f"{kind}-{digit}"]=((low+high)*.5,(ax+bx)*.5,(az+bz)*.5,size[0]+.62,size[1]+.62,(high-low)*.42,.065)
    return profiles


def joint_capsule(profiles,label):
    y,x,z,rx,rz,half,saddle=profiles[label]
    # The source W59 kidney-ring convention is retained in the two wrist profiles;
    # the first CMC reverses curvature across its two axes at the same saddle station.
    score=label in ("radiocarpal","midcarpal","thumb-cmc")
    n=48 if score else 14
    fit=1 if half>=.7 else .9
    lobes=.115 if label=="radiocarpal" else .094 if label=="midcarpal" else .05
    ring_sets=[]
    for internal in (False,True):
        levels=((-1,.45),(-.79,.74),(-.43,.91),(0,1),(.43,.93),(.79,.76),(1,.44)) if score else ((-1,.45),(-.60,.81),(0,1),(.6,.82),(1,.44))
        ratio=.72 if internal else 1.
        radius=.82 if internal else 1.
        ring_sets.append([anatomical_ring(y+half*t*ratio,x+.22*t*fit,z+.28*t*fit,rx*f*radius,rz*f*radius,
            phase=.8+.26*t,saddle=saddle*f*(1 if label!="radiocarpal" else -.8),lobes=lobes,count=n) for t,f in levels])
    return tuple(ring_sets)


def add_joint(rows,side,joint):
    return nested(rows,side+"_"+joint.replace("-","_"),side,*joint_capsule(articular_profiles(),joint))


def add_tunnel(rows,side):
    return sleeve(rows,side+"_carpal_roof_floor",side,*tunnel_rings())


RETINACULAR_PILLARS=(("scaphoid-tubercle","scaphoid","proximal"),
                    ("pisiform","pisiform","proximal"),
                    ("trapezium-tubercle","trapezium","distal"),
                    ("hook-of-hamate","hamate","distal"))


def insertion_patches():
    outside,_=tunnel_rings()
    for label,bone,band in RETINACULAR_PILLARS:
        tissue=[p for ring in (outside[:4] if band=="proximal" else outside[5:]) for p in ring]
        osseous=[p for ring in bones_mm()[bone] for p in ring]
        start,end=min(((a,b) for a in tissue for b in osseous),key=lambda pair:dist(*pair))
        length=dist(start,end)
        u=tuple((b-a)/length for a,b in zip(start,end))
        guide=((-u[2],0,u[0]) if abs(u[1])<.90 else (u[1],-u[0],0))
        magnitude=sqrt(sum(x*x for x in guide))
        v=tuple(i/magnitude for i in guide)
        w=(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
        rings=[]
        for advance,radius in ((.055,.025),(.30*length,.23),(.70*length,.23),(length-.055,.025)):
            rings.append([tuple(a+advance*b+radius*(cos(2*pi*i/12)*c+.65*sin(2*pi*i/12)*d)
                                for a,b,c,d in zip(start,u,v,w)) for i in range(12)])
        yield label,bone,band,start,end,rings


def add_insertions(rows,side):
    return [loft(rows,side+"_"+label.replace("-","_")+"_retinacular_insertion",paired(rings,side))
            for label,_,_,_,_,rings in insertion_patches()]


def add_contents(rows,side,local=False,with_bursae=False):
    meshes=[]
    for kind in FLEXOR_KINDS:
        for i in range(4):
            profile=flexor_track(kind,i)
            if local:
                profile=profile[:len(tuple(map(soft_station,soft.clip(soft.flexor(kind,i),-86,-126))))]
            meshes.append(loft(rows,f"{side}_{kind}_{i+2}",paired(rigid_tendon_rings(profile),side)))
    thumb=flexor_track("fpl")
    if local:
        thumb=tuple(station for station in thumb if station[1]<=86.3)
    meshes.append(loft(rows,side+"_fpl",paired(rigid_tendon_rings(thumb),side)))
    meshes.append(loft(rows,side+"_median",paired(rigid_tendon_rings(median_track()),side)))
    if with_bursae:
        for key,stations,thickness in (("radial_bursa",radial_bursa(),.37),("common_bursa",common_bursa(),.60)):
            meshes.append(sleeve(rows,side+"_"+key,side,rigid_tendon_rings(stations,32,thickness),rigid_tendon_rings(stations,32)))
    return meshes


def add_forearm(rows,side):
    names=[]
    stations={"radius":((-3,-14,22,8,8),(7,-13.6,22,9.2,9),(18,-12.1,22,11.8,9.7),(24,-10.5,21.4,13.1,9.9),(28.9,-9.6,20.5,12.9,8.7)),
              "ulna":((-3,18,21.8,6.8,7.2),(8,18,21.7,6.1,6.4),(17,17.3,20.7,5.7,5.7),(24,17.7,20.4,5.9,5.5),(26.5,19.3,18.7,3.0,3.5)),
              "triangular_fibrocartilage":((26.9,17.1,19.8,4.7,4.5),(27.6,16.6,20.,5.45,4.25),(28.5,16.0,20.,5.7,4.5),(28.92,15.95,20.,4.6,3.9))}
    for name,profile in stations.items():
        rings=[anatomical_ring(y,x,z,rx,rz,phase=1.20,count=36) for y,x,z,rx,rz in profile]
        names.append(loft(rows,side+"_"+name,paired(rings,side)))
    return names


def extensor_tracks(rows,side):
    source=bones_mm()
    tracks=[]
    for i in range(1,6):
        bones=[k for k in source if k==f"metacarpal-{i}" or k.startswith(f"digit-{i}-")]
        rings=[]
        for name in bones:
            for k in (1,3,5):
                ring=source[name][k]
                x,y,_=ring_centre(ring)
                z=max(p[2] for p in ring)+2.40
                rings.append(anatomical_ring(y,x,z,1.18,.82,count=16,lobes=.02))
        tracks.append(loft(rows,f"{side}_extensor_{i}",paired(rings,side)))
    return tracks


def gross(rows,sides=SIDES):
    all_parts=[]
    for side in sides:
        bones=[loft(rows,side+"_"+name.replace("-","_"),parts) for name,parts in osteology.side_bones(side).items()]
        joints=[add_joint(rows,side,label) for label in articular_profiles()]
        tissue=[add_tunnel(rows,side),*add_contents(rows,side,with_bursae=True),*add_forearm(rows,side),*extensor_tracks(rows,side),*add_insertions(rows,side)]
        all_parts.append(merge(rows,side+"_side",(*bones,*joints,*tissue)))
    return merge(rows,"whole",all_parts)


def primary_rig():
    joints=[("bilateral-articular-root",None,(0,0,0,0))]
    landmarks=[]
    for side in SIDES:
        wrist=len(joints)
        joints.append((side+"-wrist",0,(.82,.66,-.4,.4)))
        lookup={}
        for kind in articular_profiles():
            tokens=kind.split("-")
            i=int(tokens[-1]) if tokens[-1].isdigit() else None
            parent=wrist
            if kind.startswith("mcp-"):
                parent=lookup["thumb-cmc" if i==1 else f"common-cmc-{i}"]
            elif kind.startswith(("pip-","thumb-ip-")):
                parent=lookup[f"mcp-{i}"]
            elif kind.startswith("dip-"):
                parent=lookup[f"pip-{i}"]
            at=len(joints)
            lookup[kind]=at
            joints.append((side+"-"+kind,parent,(.66,.87,-.23,.23) if parent!=wrist else (.31,.41,-.15,.15)))
            lead=paired(joint_capsule(articular_profiles(),kind)[0],side)[3][0]
            landmarks.append((side+"-"+kind+"-capsular-rim",at,lead))
        for name in ("radial","ulnar"):
            point=paired(tunnel_rings()[0],side)[6][N_TUNNEL//2 if name=="radial" else 0]
            landmarks.append((side+"-"+name+"-retinacular-attachment-reference",wrist,point))
        for label,_,_,_,_,rings in insertion_patches():
            landmark=paired(rings,side)[-1][0]
            landmarks.append((side+"-"+label+"-retinacular-insertion",wrist,landmark))
    joints.extend((iri,0,(0,0,0,0)) for iri in CAVITIES)
    return joints,landmarks


def rig():
    joints,anchors=primary_rig()
    joint_text=[]
    for name,parent,limits in joints:
        iri=name if name.startswith("urn:") else ASSET+"#"+name
        parent_ref="" if parent is None else f"parent:{parent},"
        joint_text.append(f'{{iri:"{iri}",{parent_ref}swing_twist_rad:{xyz(limits)},solver_regime:0,epistemic_tier:6,observation_method:0,confidence_q8:158,flags:0,provenance_assertion_idx:0}}')
    closures=[]
    for name,joint,point in anchors:
        closures.append(f'{{iri:"{ASSET}#{name}",joint_a:0,joint_b:{joint},closure_type:0,anchor_a_m:{xyz(point)},anchor_b_m:{xyz(point)},'
                        'stiffness_n_m:7.5,damping_n_s_m:0.34,rest_angle_rad:0.0,tolerance_m:0.0001,provenance_word:0}')
    return ('let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:sealed.asset,joints:['+
            ",".join(joint_text)+'],loop_closures:['+",".join(closures)+']});')


def plane(kind):
    return (0,1,0,-.001*AXIAL_Y[kind])


def stem(scope):
    return SLUG if scope=="whole" else scope+"-registered"


def field(scope):
    rows=draft()
    tissue=WALL
    cavity=NEUTRAL
    refinement=""
    padding=.003
    if scope=="whole":
        mesh=gross(rows)
        planes=PLANES
    else:
        side,_,suffix=scope.partition("-")
        kinds=[k for k in KINDS if suffix==k or suffix.startswith(k+"-")]
        assert len(kinds)==1
        kind=kinds[0]
        mode=suffix[len(kind)+1:]
        planes=((scope,plane(kind)),)
        if kind!="carpal":
            mesh=add_joint(rows,side,kind)
            cavity=CAVITIES[1 if kind=="radiocarpal" else 2]
        elif mode=="interface":
            variant=os.environ.get("W79_P3_WRIST_FIELD","full")
            if variant=="full":
                mesh=add_tunnel(rows,side)
            else:
                out,inner=tunnel_rings()
                if variant=="centered" or variant.startswith("wall-"):
                    out,inner=out[5:10],inner[5:10]
                    padding=.0007
                elif variant=="narrow":
                    out,inner=out[4:11],inner[4:11]
                    padding=.0012
                else:
                    raise ValueError(variant)
                if variant.startswith("wall-"):
                    factor=float(variant[5:])
                    for i,ring in enumerate(out):
                        cx,_,cz=ring_centre(ring)
                        out[i]=[(cx+(x-cx)*factor,y,cz+(z-cz)*factor) for x,y,z in ring]
                mesh=sleeve(rows,side+"_registered_open_roof",side,out,inner)
            cavity=CAVITIES[0]
            x=.085 if side=="right" else -.085
            refinement=f',refinement_bounds:[{xyz((x-.021,.069,-.012))},{xyz((x+.021,.077,.016))}]'
        else:
            tissue=CONTENTS if mode=="contents" else WALL
            pieces=add_contents(rows,side,local=True,with_bursae=mode=="populated")
            if mode=="populated":
                pieces.append(add_tunnel(rows,side))
            mesh=merge(rows,"regional",pieces)
    rows.append(f'let sealed=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",{{mesh:{mesh},entity_iri:"{ASSET}",'
                f'wall_iri:"{tissue}",lumen_iri:"{cavity}",resolution:{56 if scope=="whole" else 48},padding:{padding},narrow_band_voxels:4.0{refinement}}});')
    asset="sealed.asset"
    if scope=="whole":
        rows.append(rig())
        asset="rigged.container_10d"
    bank={stem(scope)+".10d":asset,stem(scope)+".sdfb":"sealed.field"}
    for i,(name,p) in enumerate(planes):
        rows.append(f'let cut_{i}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:{asset},plane_abcd:{xyz(p)}}});')
        bank["sections/"+name+".json"]=f"cut_{i}.descriptor"
    return W.produce(RUN/("field-"+scope),A.file_bank(rows,bank))


def raw(side=None):
    rows=draft()
    gross(rows,(side,) if side else SIDES)
    bank={}
    for name in ((side+"_side",) if side else ("whole","left_side","right_side")):
        token=name+"_asset"
        entity=ASSET+"#"+name.replace("_","-")
        rows.append(f'let {token}=capability.invoke("hypermedia.manifold.compile_10d",{{mesh:{name},entity_iri:"{entity}"}});')
        bank[name+".10d"]=token
    return W.produce(RUN/("geometry"+ ("-"+side if side else "")),A.file_bank(rows,bank))


REGIONS=tuple(f"{s}-{k}" for s in SIDES for k in ("radiocarpal","midcarpal","thumb-cmc","carpal-interface","carpal-contents","carpal-populated"))


if __name__=="__main__":
    if "probe" in sys.argv:
        print(raw(sys.argv[2] if len(sys.argv)>2 else None),flush=True)
    if "field" in sys.argv:
        names=sys.argv[sys.argv.index("field")+1:] or REGIONS
        with ThreadPoolExecutor(max_workers=3) as pool:
            for folder in pool.map(field,names):
                print(folder,flush=True)
