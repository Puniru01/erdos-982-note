#!/usr/bin/env python3
"""Reconstruct and verify the finite-order certificates. No SAT solver required."""
import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import secrets
from contextlib import contextmanager
import time
import zipfile
from itertools import product
from pathlib import Path

import domains

HERE = Path(__file__).resolve().parent
ARCHIVE = {18: 'order18-lrat.tar.xz', 20: 'order20-brup.zip'}
SUFFIX = '.exe' if os.name == 'nt' else ''


def need(ok, *data):
    if not ok:
        raise ValueError(' '.join(str(x) for x in data))


def sha_file(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def copy_checked(src, dest, size, checksum):
    h = hashlib.sha256()
    count = 0
    with dest.open('wb') as f:
        while chunk := src.read(2**20):
            count += len(chunk)
            need(count <= size, 'file too long', dest.name)
            f.write(chunk)
            h.update(chunk)
    need(count == size and h.hexdigest() == checksum, 'bad size or digest', dest.name)


def coverage(db):
    cases = db['order18']
    branches = {''.join(map(str, sorted(t, reverse=True)))
                for t in product(range(1, 9), repeat=3) if sum(t)==18}
    need(set(cases) == branches and len(branches)==7, 'order 18 branches')
    for tag,c in cases.items():
        options = 'h4s' if tag=='666' else 'h4'
        need(c['gap']==tag and c['member']==tag+'.lrat',tag,'label')
        need(c['args']==['18','--gap='+tag,'--opts='+options,'--T=3'],tag,'parameters')
    need(sum(c['checked_additions'] for c in cases.values())==1456489, 'LRAT total')
    # The 666 model fixes AB >= BC >= CA by dihedral relabelling.
    # Only permutations preserving the ordered gaps are permitted.
    from itertools import permutations
    orders=[s for s in product((1,2,3),repeat=3) if set(s)==set(range(1,max(s)+1))]
    need(len(orders)==13,'side orders')
    raw=0
    for a in product(range(1,9),repeat=3):
        if sum(a)!=18:
            continue
        for order in orders:
            raw+=1
            choices=set()
            for p in permutations(range(3)):
                tag=''.join(str(a[j]) for j in p)
                u,v,w=(order[j] for j in p)
                if tag in cases and (tag!='666' or u>=v>=w):
                    choices.add(tag)
            need(len(choices)==1,'order 18 coverage',a,order)
    need(raw==364,'order 18 raw count',raw)
    print('PASS order 18 coverage: 364 ordered types, 7 proof domains (666 sorted by symmetry).',flush=True)
    domains.coverage(db['order20'])
    need(sum(c['RUP'] for c in db['order20'].values())==13999814,'RUP total')
    pinned = {}
    for line in (HERE/'order20/models.sha256').read_text(encoding='ascii').splitlines():
        h,path = line.split()
        need(path not in pinned and re.fullmatch(r'Main/[a-z_]+\.py',path),'model path',path)
        pinned[path]=h
        need(sha_file(HERE/'order20'/path)==h,'model digest',path)
    found={'Main/'+p.name for p in (HERE/'order20/Main').glob('*.py')}
    need(found==set(pinned) and len(pinned)==18,'set of reviewed sources')
    print('PASS 18 geometric source modules match the recorded SHA-256 values.',flush=True)


def binary(folder, source, compiler):
    exe = folder/(source.stem+SUFFIX)
    cmd = [compiler]
    if Path(compiler).stem.lower()=='zig':
        cmd.append('c++')
    cmd.extend(['-O3','-std=c++17',str(source),'-o',str(exe)])
    subprocess.run(cmd, check=True,cwd=folder)
    need(exe.is_file(),'compiler did not write',exe.name)
    return exe


def formula18(exe,c):
    data=subprocess.check_output([exe,*c['args'],'--cnf'],cwd=exe.parent)
    if os.name=='nt':
        data=data.replace(b'\r\n',b'\n')
    need(data.split(b'\n',1)[0]==f"p cnf {c['variables']} {c['clauses']}".encode('ascii'),'wrong header')
    need(hashlib.sha256(data).hexdigest()==c['dimacs_sha256'],'wrong DIMACS',c['gap'])
    return data


def check18(exe,c,proof):
    tag=c['gap']
    result=subprocess.check_output([exe,*c['args'],'--lrat='+proof.name],
                                   cwd=exe.parent, text=True).strip()
    expected=f"18 ({','.join(tag)}) {c['clauses']} clauses, {c['checked_additions']} LRAT clauses verified; UNSAT."
    need(result==expected, 'unexpected result',result)
    print('PASS',result,flush=True)


def run18(db, selected, archive, folder, compiler):
    cases=db['order18']
    checker=binary(folder,HERE/'order18/rank.cpp',compiler)
    for label in sorted(selected,reverse=True):
        data=formula18(checker,cases[label])
        print('DIMACS',label,hashlib.sha256(data).hexdigest(),flush=True)
    if archive is None:
        return
    seen=set()
    remaining=set(selected)
    with tarfile.open(archive,mode='r|xz') as packet:
        for member in packet:
            if member.isdir():
                continue
            need(member.isfile() and member.name not in seen, 'unexpected member',member.name)
            seen.add(member.name)
            label=member.name.removesuffix('.lrat')
            need(label in cases and cases[label]['member']==member.name, 'unknown proof',member.name)
            if label not in selected:
                continue
            c=cases[label]
            proof=folder/'trace.lrat'
            with packet.extractfile(member) as src:
                copy_checked(src,proof,c['proof_bytes'],c['proof_sha256'])
            check18(checker,c,proof)
            proof.unlink()
            remaining.remove(label)
            if not remaining and len(selected)<len(cases):
                break
    need(not remaining, 'missing proofs',sorted(remaining))
    if len(selected)==len(cases):
        need(seen=={c['member'] for c in cases.values()},'order 18 packet members')


def probe(exe):
    # The first four clauses are inconsistent, but do not have a unit.
    cnf=b"p cnf 3 5\n1 2 0\n1 -2 0\n-1 2 0\n-1 -2 0\n3 0\n"
    axi=b'i\x02\x04\x06\x08\x00'
    pos=b'a\x02\x00a\x00'
    bad=[axi+b'a\x00',axi+pos+b'\x00',axi[:-2]+b'\x00'+pos,
         axi+b'a\x06\x00a\x00',axi+b'a\x08\x00a\x00',axi+b'a\x02\x00d\x08\x00a\x00']
    path=exe.parent/'probe.brup'
    for i,code in enumerate([axi+pos]+bad):
        path.write_bytes(code)
        p=subprocess.run([exe,path.name],input=cnf,cwd=exe.parent,capture_output=True)
        expected=0 if i==0 else (2 if exe.stem=='check' else 1)
        need(p.returncode==expected,exe.stem,'failed self-test',i,p.stdout,p.stderr)
    print('PASS',exe.stem,'1 positive and 6 negative tests.',flush=True)


def check20(exe,label,c,formula,proof):
    t=time.monotonic()
    out=subprocess.check_output([exe,proof.name],cwd=exe.parent,input=formula).decode('ascii').strip()
    i=c['input']
    if exe.stem=='check':
        expected=f"VERIFIED vars={i['vars']} clauses={i['clauses']} selected={c['selected']} RUP={c['RUP']} deletions={c['deletions']}"
        need(out==expected,label,'checker result',out)
    else:
        expected=f"ACCEPT n={i['vars']} m={i['clauses']} axioms={c['selected']} RUP={c['RUP']} deletions={c['deletions']} "
        need(out.startswith(expected),label,'second checker result',out)
    print('PASS',label,exe.stem,out,f"({time.monotonic()-t:.2f}s)",flush=True)


def run20(db,selected,archive,folder,compiler,which):
    cases=db['order20']
    if archive is None:
        for label in sorted(selected):
            data=domains.formula(label,cases[label])
            print('DIMACS',label,hashlib.sha256(data).hexdigest(),flush=True)
            del data
        return
    names=['check','full'] if which=='both' else [which]
    programs=[binary(folder,HERE/'order20'/(name+'.cpp'),compiler) for name in names]
    for exe in programs:
        probe(exe)
    with zipfile.ZipFile(archive,'r') as packet:
        need(sorted(packet.namelist())==sorted(k+'.brup.gz' for k in cases),'order 20 packet members')
        for label in sorted(selected,key=lambda k:cases[k]['RUP']):
            c=cases[label]
            proof=folder/'trace.brup'
            wrapped=folder/'trace.brup.gz'
            with packet.open(label+'.brup.gz') as src:
                copy_checked(src,wrapped,c['proof_bytes'],c['proof_sha256'])
            with gzip.open(wrapped,'rb') as src, proof.open('wb') as dest:
                shutil.copyfileobj(src,dest,length=2**20)
            wrapped.unlink()
            data=domains.formula(label,c)
            print('DIMACS',label,hashlib.sha256(data).hexdigest(),flush=True)
            for exe in programs:
                check20(exe,label,c,data,proof)
            del data
            proof.unlink()


@contextmanager
def workspace(root):
    if root is None:
        with tempfile.TemporaryDirectory(prefix='erdos982-') as tmp:
            yield Path(tmp).resolve()
        return
    # In managed Windows profiles a 0700 temporary directory can deny
    # access to the compiler. Inherit the ACL of a private scratch area.
    folder=root.resolve()/('erdos982-'+secrets.token_hex(12))
    folder.mkdir(parents=True,exist_ok=False)
    try:
        yield folder
    finally:
        for name in ['trace.lrat','trace.brup','trace.brup.gz','probe.brup']:
            (folder/name).unlink(missing_ok=True)
        for name in ['rank','check','full']:
            for suffix in [SUFFIX,'.pdb']:
                (folder/(name+suffix)).unlink(missing_ok=True)
        if not any(folder.iterdir()):
            folder.rmdir()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--assets',type=Path,default=HERE/'assets',help='directory with the two release archives')
    ap.add_argument('--scratch',type=Path,help='use a private working folder with inherited permissions')
    ap.add_argument('--order',type=int,choices=(18,20))
    ap.add_argument('--checker',choices=('check','full','both'),default='check',
                    help='order 20 checker: compact, second implementation, or both')
    ap.add_argument('--cxx',default=os.environ.get('CXX','c++'),help='C++17 compiler command or path, e.g. g++ or zig')
    ap.add_argument('--case',dest='labels',action='append',help='choose one domain, e.g. 882 or E992; repeatable')
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--coverage',action='store_true',help='enumerate the support cases and check the geometry file hashes only')
    mode.add_argument('--formulas',action='store_true',help='regenerate the selected formulas, no proof archives required')
    mode.add_argument('--sample',action='store_true',help='replay one short proof per selected order')
    args=ap.parse_args()
    if sys.version_info<(3,11) or not __debug__:
        raise SystemExit('Run with Python 3.11+ without -O or -OO.')
    db=json.loads((HERE/'cases.json').read_bytes())
    coverage(db)
    if args.coverage:
        print('Coverage only. No formula or proof replayed.')
        return
    picked={n:set(db['order'+str(n)]) for n in ARCHIVE if not args.order or args.order==n}
    if args.labels:
        need(not args.sample,'Use either --sample or --case.')
        need(set(args.labels)<=set().union(*picked.values()),'invalid label or order')
        for labels in picked.values():
            labels.intersection_update(args.labels)
    if args.sample:
        for labels in picked.values():
            labels.intersection_update(['882','E992'])
    total=0
    for n,selected in picked.items():
        if not selected:
            continue
        archive=None
        if not args.formulas:
            archive=args.assets.resolve()/ARCHIVE[n]
            record=db['archives'][archive.name]
            need(archive.is_file(),'missing archive',archive,'(see REPRODUCE.md)')
            need(archive.stat().st_size==record['bytes'] and sha_file(archive)==record['sha256'],
                 'archive hash mismatch',archive.name)
            print('PASS archive',archive.name,flush=True)
        with workspace(args.scratch) as folder:
            if n==18:
                run18(db,selected,archive,folder,args.cxx)
            else:
                run20(db,selected,archive,folder,args.cxx,args.checker)
        total+=len(selected)
    need(total>0,'no domains selected')
    if args.formulas:
        print('PASS',total,'formula digests only. No logical replay.')
    else:
        print('PASS',total,'of 25 domains replayed. Geometry must be checked separately.')


if __name__=='__main__':
    main()
