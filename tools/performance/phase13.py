#!/usr/bin/env python3
"""Replay a verified Phase 12 seed to time paired close, fsync and preallocation."""
import argparse
from datetime import datetime
import json
import math
import os
from pathlib import Path
import shutil
from statistics import median
import subprocess as sp
import sys
import tempfile

from phase11 import ENV, HERE, ROOT, save_csv
from phase12_review import matched, read, select, filesystem

REV='3036be6c17dcef68f770db03af63ef356d3927f7'
MODES=('finish','fd','reserve')


def instrument(src):
    for h in ('phase11_trace.h','phase13_trace.h'):
        shutil.copyfile(HERE/h,src/'include'/h)

    def edit(file, changes):
        p=src/'source'/file
        text=p.read_text()
        for old,new in changes:
            if text.count(old)!=1:
                raise ValueError(f'Unexpected {file} anchor {old}')
            text=text.replace(old,new)
        p.write_text('#include "phase13_trace.h"\n'+text)

    edit('sequencing.cpp',[
        ('{ raw=fd; return; }','''{
                try { p13::trace.allocate(fd); }
                catch(...) { ::close(fd); std::remove(part.c_str()); throw; }
                raw=fd; return;
            }'''),
        ('auto future=pool->submit([second]{second->seal();});','''const double t=p13::now();
            auto future=pool->submit([second,t]{
                const double start=p13::now();
                p13::trace.delay=start-t;
                second->seal();
                p13::trace.r2=p13::now()-start;
            });
            const double first_start=p13::now();'''),
        ('try { first.seal(); }','try { first.seal(); p13::trace.r1=p13::now()-first_start; }'),
        ('            future.get();','''            future.get();
            p13::trace.close=p13::now()-t;
            p13::trace.mark();'''),
        ('auto launch_workers=[&] {','''p13::trace.begin();
        auto launch_workers=[&] {'''),
        ('out1.write_vectors(left.data(),static_cast<int>(used));','''if(used!=1) throw std::runtime_error("Phase 13 requires one block per mate");
                        const auto bytes=left[0].iov_len+right[0].iov_len;
                        const double t=p13::now(),c=p13::cpu();
                        out1.write_vectors(left.data(),static_cast<int>(used));'''),
        ('out2->write_vectors(right.data(),static_cast<int>(used));','''out2->write_vectors(right.data(),static_cast<int>(used));
                        p13::trace.record(t,c,bytes);'''),
        ('out1.write(data.r1.view());','''const double t=p13::now(),c=p13::cpu();
                        out1.write(data.r1.view());'''),
        ('if(paired && !split) out2->write(data.r2.view());','''if(paired && !split) out2->write(data.r2.view());
                        p13::trace.record(t,c,data.r1.view().size()+data.r2.view().size());'''),
        ('const auto memory=budget.stats();','''p13::trace.mark();
        const auto memory=budget.stats();''')])
    edit('run_integrity.cpp',[
        ('for(const auto& p:files) {check_interrupted();sync_regular_file(p);}', '''for(const auto& p:files) {
        check_interrupted();
        const double start=p13::now();
        sync_regular_file(p);
        const double seconds=p13::now()-start;
        if(p.extension()==".fastq") {
            auto& result=p13::trace;
            if(p.stem().string().find("_R1")!=std::string::npos) result.sync1=seconds;
            else result.sync2=seconds;
            ++result.syncs;
        }
    }''')])
    edit('radiSeqSimulator.cpp',[
        ('transaction.commit(std::move(manifest));','''const double start_commit=p13::now();
        transaction.commit(std::move(manifest));
        p13::trace.commit=p13::now()-start_commit;
        p13::trace.mark();
        p13::trace.report();''')])


def build(src,jobs):
    archive=src/'src.tar'
    sp.run(['git','archive','-o',archive,REV,'source','include','Makefile.native'],cwd=ROOT,check=True)
    sp.run(['tar','xf',archive,'-C',src],check=True)
    instrument(src)
    sp.run(['make','-s','-C',src,'-f','Makefile.native',f'-j{jobs}','PERF=lto','CXX=g++','all'],check=True)
    return src/'objects-native/lto/RadiSeq'


def device_gb(a,b):
    if a<0 or b<a:
        return None
    return (b-a)*512/1e9


def parse(folder,mode,size,wall):
    points=[]
    timings=[]
    for line in (folder/'process.log').read_text().splitlines():
        if line.startswith('P13W '):
            _,index,t,count,wr,cpu,sectors=line.split()
            if int(index)!=len(points):
                raise ValueError('Unordered snapshots')
            points.append((float(t),int(count),float(wr),float(cpu),int(sectors)))
        elif line.startswith('P13 '):
            timings.append([float(s) for s in line.split()[1:]])
    if len(points)!=7 or len(timings)!=1 or len(timings[0])!=10:
        raise ValueError('Missing or duplicated Phase 13 data')
    if any(not all(math.isfinite(x) and x>=0 for x in s[:4]) for s in points):
        raise ValueError('Invalid snapshot')
    if not all(math.isfinite(x) and x>=0 for x in timings[0]):
        raise ValueError('Invalid time')
    reservations,alloc,r1,r2,delay,close,commit,syncs,s1,s2=timings[0]
    if (reservations!=(2 if mode=='reserve' else 0) or syncs!=2 or
        max(r1,r2+delay)>close+1e-5 or s1+s2>commit+1e-5 or
        points[0][1]!=0 or points[4][1]!=size or points[-1][0]>wall):
        raise ValueError('Incomplete allocation, close or commit')
    windows=[]
    for label,a,b in zip(('Q1','Q2','Q3','Q4','close','publish_commit'),points,points[1:]):
        dt,n,wr,cpu=[b[i]-a[i] for i in range(4)]
        if (not dt>0 or not 0<=wr<=dt+0.001 or not cpu>=0 or n<0 or
            (label.startswith('Q') and n==0) or (not label.startswith('Q') and n!=0)):
            raise ValueError('Invalid counter delta')
        gb=device_gb(a[4],b[4])
        windows.append(dict(stage=label,elapsed_s=dt,bytes=n,logical_GB_s=n/1e9/dt,
                            write_s=wr,writer_cpu_s=cpu,device_GB=gb,
                            device_GB_s=None if gb is None else gb/dt))
    save_csv(folder/'windows.csv',windows)
    _,_,write,cpu,_=points[4]
    return dict(reserve_s=alloc,pipeline_s=points[4][0],write_s=write,write_cpu_s=cpu,
                off_cpu_s=max(0,write-cpu),r1_close_s=r1,r2_close_s=r2,r2_dispatch_s=delay,
                close_s=close,commit_s=commit,r1_sync_s=s1,r2_sync_s=s2,
                tail_s=points[6][0]-points[4][0],
                q4_GB_s=windows[3]['logical_GB_s'],q4_device_GB_s=windows[3]['device_GB_s'],
                tail_device_GB=device_gb(points[4][4],points[6][4]))


def replay(bench, adapters, root, out, exe, ref, meta, mode, index):
    size=int(ref['fastq_bytes'])
    seed=int(ref['seed'])
    cpus=meta['cpus']
    folder=out/f'{index:02d}-{mode}'
    folder.mkdir()
    spec=dict(exe=str(exe),data=str(ROOT/'radiSeqData'))
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        work=Path(temp)
        argv,env=adapters.command('dev',spec,root,work,cpus,seed,meta['options'])
        env.update(ENV)
        arm='finish' if mode=='finish' else 'fd'
        env.update(RADISEQ_FASTQ_MODE=arm,P13_RESERVE=str(int(mode=='reserve')),
                   P13_MATE_BYTES=str(size//2))
        cmd=['taskset','-c',','.join(map(str,meta['cpu_order'][:cpus])),*argv]
        bench.dump(folder/'command.json',dict(argv=cmd,environment=env))
        log=folder/'process.log'
        stats=bench.measure(cmd,work,env,log,3600)
        if stats['exit_code']!=0:
            raise RuntimeError(f'Failed in {folder}\n{log.read_text()[-650:]}')
        manifest=work/'reads/simulation_manifest.json'
        shutil.copyfile(manifest,folder/manifest.name)
        m=json.loads(manifest.read_text())
        expected=dict(status='complete',fastq_mode=arm,quality_sampler='indexed',
                      base_call_method='avx512',reverse_complement='avx2',
                      executable_sha256=bench.digest(exe),thread_budget=cpus,
                      paired_end=True,read_length=150)
        if (any(m[k]!=v for k,v in expected.items()) or
            m['reference_identity']['reference_sha256']!=meta['reference_sha256'] or
            sum(m['reads_per_cell'])!=2*meta['pairs']):
            raise ValueError(f'Unexpected manifest in {folder}')
        timing=parse(folder,mode,size,stats['wall_s'])
        mates=sorted((work/'reads').glob('*.fastq'))
        if len(mates)!=2 or any(p.stat().st_size!=size//2 for p in mates):
            raise ValueError('Unexpected mate size')
        hashes={k:bench.digest(path) for k,path in zip(('r1_sha256','r2_sha256'),mates)}
        if any(ref[k]!=v for k,v in hashes.items()):
            raise ValueError('FASTQ output differs from verified Phase 12 seed')
        return dict(mode=mode,seed=seed,bytes=size,mbps=meta['pairs']*300/1e6/stats['wall_s'],
                    **stats,**timing,**hashes)


def summarize(rows):
    print('\nDiagnostic medians in seconds, overlapping intervals')
    print(f"{'metric':18}",*(f'{name:>10}' for name in MODES))
    def middle(mode,key):
        values=[r[key] for r in rows if r['mode']==mode]
        return median(values) if None not in values else None
    for key in ('wall_s','reserve_s','pipeline_s','write_s','write_cpu_s','off_cpu_s',
                'r1_close_s','r2_close_s','r2_dispatch_s','close_s','commit_s',
                'r1_sync_s','r2_sync_s','tail_s','q4_GB_s','q4_device_GB_s','tail_device_GB','mbps'):
        values=[middle(mode,key) for mode in MODES]
        print(f'{key:18}',*(f'{v:10.4f}' if v is not None else '       n/a' for v in values))
    grouped={}
    for r in rows:
        grouped.setdefault(r['seed'],{})[r['mode']]=r['wall_s']
    for name,base in [('fd','finish'),('reserve','fd')]:
        savings=[1000*(d[base]-d[name]) for d in grouped.values()]
        print(f'{name} vs {base} ms saved per seed',*(f'{v:+.1f}' for v in savings))
    print('Device counters include unrelated traffic. Tail covers pipeline end through commit.')
    print('One run per arm is a screening test.' if len(grouped)==1 else 'All paired hashes verified.')


def run(root, suite, rounds, jobs):
    sys.path.insert(0,str(suite.resolve()))
    import adapters
    import bench
    adapters.PROFILES['sustained']=(120,80)
    meta=json.loads((root/'experiment.json').read_text())
    refs=matched(read(root/'trials.csv'),meta)
    cpus=meta['cpu_order'][:meta['cpus']]
    if (len(cpus)<5 or len(set(cpus))!=meta['cpus'] or
        not set(cpus)<=os.sched_getaffinity(0) or len(refs)<rounds):
        raise ValueError('Need the original CPU allocation and one saved seed per round')
    if bench.digest(root/'synthetic.fa')!=meta['reference_sha256']:
        raise ValueError('Phase 12 reference changed')
    for name,digest in meta['builds']['fd']['files'].items():
        if bench.digest(ROOT/'radiSeqData'/name)!=digest:
            raise ValueError(f'Changed model input {name}')
    sizes=[int(g['control']['fastq_bytes']) for g in refs[:rounds]]
    if any(n<=0 or n%2 for n in sizes):
        raise ValueError('Expected two equal-sized PE150 FASTQs')
    if shutil.disk_usage(root.parent).free < 1.15*max(sizes)+750000000:
        raise ValueError('Insufficient space for one trial')
    out=root.parent/datetime.now().strftime('phase13-%Y%m%d-%H%M%S-%f')
    out.mkdir()
    if out.stat().st_dev!=root.stat().st_dev:
        raise ValueError('Place Phase 12 and 13 on the same filesystem')
    print(f'{root.name}   {meta["options"]["profile"]}   {meta["cpus"]} CPUs   '
          f'{3*sum(sizes)/1e9:.2f} GB FASTQ writes. Output {out}',flush=True)
    rows=[]
    orders=[MODES[i:]+MODES[:i] for i in range(rounds)]
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        exe=build(Path(tmp),jobs)
        bench.dump(out/'experiment.json',dict(source=str(root),revision=REV,order=orders,
                   binary=bench.digest(exe),filesystem=filesystem(out),cpu_order=cpus,
                   reference_sha256=meta['reference_sha256'],profile=meta['options']['profile']))
        for group,order in zip(refs,orders):
            for mode in order:
                i=len(rows)+1
                print(f'[{i}/{3*rounds}] {mode}',flush=True)
                row=replay(bench,adapters,root,out,exe,group['control'],meta,mode,i)
                print(f"  {row['wall_s']:.3f} s, both Phase 12 hashes matched",flush=True)
                rows.append(row)
                save_csv(out/'timing.csv',rows)
    summarize(rows)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--p12',type=Path,help='Phase 12 results (defaults to latest)')
    p.add_argument('--suite',type=Path,default=Path.home()/'Downloads/RadiSeq-Bench')
    p.add_argument('--jobs',type=int,default=5)
    p.add_argument('--rounds',type=int,choices=(1,3),default=1)
    args=p.parse_args()
    if args.jobs<1 or not (args.suite/'bench.py').is_file():
        p.error('Set a positive job count and --suite to RadiSeq-Bench v1.1')
    try:
        run(select(args.p12,12,'trials.csv'),args.suite,args.rounds,args.jobs)
    except (KeyError,ValueError,RuntimeError,OSError) as e:
        p.error(str(e))
