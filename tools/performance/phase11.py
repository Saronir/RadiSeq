#!/usr/bin/env python3
"""Diagnose RadiSeq output stalls at fixed reference size on Linux."""
import argparse
import csv
from datetime import datetime
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REV = '2108be147430c91da0f462813bedbbdc4b715f8f'
ENV = dict(RADISEQ_QUALITY_SAMPLER='indexed', RADISEQ_FASTQ_MODE='finish',
           RADISEQ_REVERSE_COMPLEMENT='avx2', RADISEQ_BASE_CALL='avx512')


def instrument(src):
    """Only edit the archived revision. Abort on ambiguous source anchors."""
    shutil.copyfile(HERE/'phase11_trace.h',src/'include/phase11_trace.h')

    def edit(file, edits):
        path = src/'source'/file
        text = path.read_text()
        for old,new in edits:
            if text.count(old) != 1:
                raise ValueError(f'Unexpected {file} anchor {old}')
            text = text.replace(old,new)
        path.write_text('#include "phase11_trace.h"\n'+text)

    edit('radiSeqSimulator.cpp', [
        ('transaction.commit(std::move(manifest));','''const double tc=p11::now();
        transaction.commit(std::move(manifest));
        p11::metric("commit",p11::now()-tc);''')])
    edit('run_integrity.cpp', [
        ('for(const auto& p:files) {check_interrupted();sync_regular_file(p);}', '''double sync=0;
    for(const auto& p:files) {
        check_interrupted();
        const double t=p11::now();
        sync_regular_file(p);
        if(p.extension()==".fastq") sync+=p11::now()-t;
    }
    p11::metric("fastq_sync",sync);''')])
    edit('sequencing.cpp', [
        ('if(second && output_mode!="buffer"){','''const double begin_close=p11::now();
        if(second && output_mode!="buffer"){'''),
        ('first.publish();','''p11::metric("close",p11::now()-begin_close);
        first.publish();'''),
        ('auto launch_workers=[&] {','''p11::Trace trace(threads);
        auto launch_workers=[&] {'''),
        ('while (!failed.load() && work.pop(job)) {','''auto& times=trace.workers[worker];
                while (!failed.load()) {
                    const double t=p11::now();
                    const bool ok=work.pop(job);
                    times.pop+=p11::now()-t;
                    if(!ok) break;
                    const double g=p11::now();'''),
        ('auto block=generate_block(job,worker,quality);','''auto block=generate_block(job,worker,quality);
                    times.generate+=p11::now()-g;'''),
        ('if (!output.push(std::move(block))) break;','''const double q=p11::now();
                    if (!output.push(std::move(block))) break;
                    times.push+=p11::now()-q;'''),
        ('out1.write(data.r1.view());','''const double t=p11::now(), c=p11::cpu();
                        out1.write(data.r1.view());'''),
        ('if(paired && !split) out2->write(data.r2.view());','''if(paired && !split) out2->write(data.r2.view());
                        trace.record(t,c,data.r1.view().size()+data.r2.view().size());'''),
        ('while (!failed.load() && output.pop(block)) {','''while (!failed.load()) {
                        const double t=p11::now();
                        const bool ok=output.pop(block);
                        const double pop=p11::now()-t;
                        trace.writer_pop+=pop;
                        trace.current.pop+=pop;
                        if(!ok) break;'''),
        ('mates.close();\n                });','''trace.flush();
                    mates.close();
                });'''),
        ('if (!credits.pop(credit)) return;','''const double t=p11::now();
                            if (!credits.pop(credit)) return;
                            trace.credit+=p11::now()-t;'''),
        ('const auto memory=budget.stats();','''trace.report();
        const auto memory=budget.stats();''')])


def build(folder, jobs):
    archive = folder/'src.tar'
    sp.run(['git','archive','-o',archive,REV,'source','include','Makefile.native'],
           check=True,cwd=ROOT)
    for name in ('base','trace'):
        src = folder/name
        src.mkdir()
        sp.run(['tar','xf',archive,'-C',src],check=True)
        if name=='trace':
            instrument(src)
        sp.run(['make','-s','-C',src,'-f','Makefile.native',f'-j{jobs}',
                'CXX=g++','PERF=lto','all'],check=True)


def save_csv(path, rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)


def parse(folder, row):
    metrics={}
    windows=[]
    total=0
    for line in (folder/'process.log').read_text().splitlines():
        if line.startswith('P11 '):
            _,key,value=line.split()
            if key in metrics:
                raise ValueError('Expected one bulk cell')
            metrics[key]=float(value)
        elif line.startswith('P11_WINDOW '):
            _,start,end,blocks,size,write,cpu,pop,maximum,dirty,wb,limit=line.split()
            start,end=float(start),float(end)
            if (end<=start or start!=(windows[-1]['end_s'] if windows else 0)
                    or not 0<int(blocks)<=128 or int(size)<=0):
                raise ValueError('Invalid trace window')
            total+=int(size)
            pages=os.sysconf('SC_PAGE_SIZE')/2**20
            windows.append(dict(start_s=start,end_s=end,blocks=int(blocks),bytes=int(size),
                cumulative_GB=total/1e9,GB_s=int(size)/1e9/(end-start),write_s=float(write),
                writer_cpu_s=float(cpu),writer_pop_s=float(pop),longest_pair_ms=float(maximum)*1000,
                dirty_MiB=int(dirty)*pages if int(dirty)>=0 else None,
                writeback_MiB=int(wb)*pages if int(wb)>=0 else None,
                dirty_threshold_MiB=int(limit)*pages if int(limit)>0 else None))
    required=set('pipeline worker_generate worker_pop worker_push writer_pop credit_wait close commit fastq_sync'.split())
    if (metrics.keys()!=required or not windows or total!=row['fastq_bytes'] or
            not 0<windows[-1]['end_s']<=metrics['pipeline']<=row['wall_s'] or
            not 0<=metrics['fastq_sync']<=metrics['commit']):
        raise ValueError(f'Incomplete diagnostic or output byte mismatch in {folder}')
    save_csv(folder/'windows.csv',windows)
    metrics['write']=sum(w['write_s'] for w in windows)
    metrics['write_cpu']=sum(w['writer_cpu_s'] for w in windows)
    metrics['write_off_cpu']=max(0,metrics['write']-metrics['write_cpu'])
    metrics['other_wall']=row['wall_s']-sum(metrics[k] for k in ('pipeline','close','commit'))
    if metrics['write']+metrics['writer_pop']>metrics['pipeline']+1e-5 or metrics['other_wall'] < -1e-5:
        raise ValueError('Impossible trace accounting')
    # Compare equal numbers of full windows. Exclude the final short block group.
    full=[w for w in windows if w['blocks']==128]
    if len(full)>=4:
        n=len(full)//4
        for name,group in [('early',full[:n]),('late',full[-n:])]:
            metrics[name+'_GB_s']=sum(w['bytes'] for w in group)/1e9/(group[-1]['end_s']-group[0]['start_s'])
    return metrics


def run(out, folder, suite, cpus, mb, low):
    sys.path.insert(0,str(suite.resolve()))
    import adapters
    import bench
    from stages import check_identity
    builds={}
    for name in ('base','trace'):
        spec=dict(exe=str(folder/name/'objects-native/lto/RadiSeq'),data=str(ROOT/'radiSeqData'),version=name)
        builds[name]=bench.check({'dev':spec},['dev'])['dev']
    os.environ.update(ENV)
    adapters.PROFILES.update(p11low=(mb,low),p11high=(mb,4*low))
    adapters.inputs(out,'p11low',424242)
    opts=dict(memory=96,seed=424242,keep=True,timeout=3600)
    meta=dict(cpu_order=bench.cpu_order()[:cpus],options=opts,builds=builds,environment=ENV,
              revision=REV,mb=mb,depths=[low,4*low],reference_sha256=bench.digest(out/'synthetic.fa'),
              trace_header_sha256=bench.digest(HERE/'phase11_trace.h'))
    bench.dump(out/'experiment.json',meta)
    rows=[]
    identities={}
    for profile,names in [('p11low',('base','trace')),('p11high',('trace','base'))]:
        opts['profile']=profile
        depth=adapters.PROFILES[profile][1]
        meta['pairs']=mb*1000000*depth//300
        expected=None
        for name in names:
            meta['tools']={'dev':builds[name]}
            i=len(rows)+1
            print(f'[{i}/4] {depth}x {name}',flush=True)
            trial=out/'trials'/f'{i:04d}-dev-{cpus}'
            payload=trial/'payload'
            try:
                row=bench.trial(out,meta,'dev',cpus,1,i)
                if row['status']!='ok' or row['pairs']!=meta['pairs']:
                    raise ValueError(f"{trial} {row['error'] or 'wrong pair count'}")
                manifest=json.loads((trial/'simulation_manifest.json').read_text())
                check_identity(manifest,identities,meta['reference_sha256'])
                fields=dict(quality_sampler='indexed',base_call_method='avx512',
                            reverse_complement='avx2',fastq_mode='finish',
                            executable_sha256=builds[name]['sha256'])
                for key,value in fields.items():
                    if manifest.get(key)!=value:
                        raise ValueError(f'Unexpected {key} in {trial}')
                r1,r2=(bench.digest(p) for p in sorted(payload.rglob('*.fastq')))
                if expected is not None and expected!=(r1,r2):
                    raise ValueError(f'Mate hash mismatch at {depth}x')
                expected=(r1,r2)
                item=dict(depth=depth,build=name,r1_sha256=r1,r2_sha256=r2,**row)
                if name=='trace':
                    item.update(parse(trial,row))
                rows.append(item)
                save_csv(out/'timing.csv',rows)
                print(f"  {row['wall_s']:.3f} s, {row['mean_cores']:.2f} mean CPUs, {row['fastq_bytes']/1e9:.2f} GB",flush=True)
            finally:
                if payload.is_dir():
                    shutil.rmtree(payload)
        print('  Both mate hashes match the unmodified build.',flush=True)
    a,b=[r for r in rows if r['build']=='trace']
    print(f'Instrumented wall seconds   {low:>6}x  {low*4:>6}x  high minus 4*low')
    for k in ('wall_s','pipeline','close','commit','other_wall','write','write_cpu','write_off_cpu',
              'writer_pop','worker_generate','worker_pop','worker_push','credit_wait','fastq_sync'):
        print(f'{k:26} {a[k]:8.3f} {b[k]:8.3f} {b[k]-4*a[k]:+12.3f}')
    print('Only pipeline + close + commit + other_wall sum to wall. Worker times are per-worker means.')
    for r in (a,b):
        if 'early_GB_s' in r:
            print(f"{r['depth']}x early / late output GB/s  {r['early_GB_s']:.2f} / {r['late_GB_s']:.2f}")
    print('One diagnostic pass per configuration. See timing.csv and trials/*/windows.csv in',out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--suite',type=Path,default=Path.home()/'Downloads/RadiSeq-Bench')
    p.add_argument('--cpus',type=int,default=min(16,len(os.sched_getaffinity(0))))
    p.add_argument('--jobs',type=int,default=5)
    profiles=p.add_mutually_exclusive_group()
    profiles.add_argument('--smoke',action='store_true',help='Use 6 Mb at 2x and 8x to test the workflow')
    profiles.add_argument('--quick',action='store_true',help='Use 36 Mb at 20x and 80x to test multiple windows')
    args=p.parse_args()
    if not 5<=args.cpus<=len(os.sched_getaffinity(0)) or args.jobs<1:
        p.error('Need at least five available CPUs and a positive job count')
    if not (args.suite/'bench.py').is_file():
        p.error('Set --suite to the RadiSeq-Bench v1.1 folder')
    out=ROOT/'integration-results'/datetime.now().strftime('phase11-%Y%m%d-%H%M%S-%f')
    out.mkdir(parents=True)
    mb,low,space=(6,2,1) if args.smoke else (36,20,10) if args.quick else (120,20,30)
    if shutil.disk_usage(out).free < space*10**9:
        p.error(f'Need {space} GB free for this diagnostic')
    print('Diagnostic output',out,flush=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        build(Path(tmp),args.jobs)
        run(out,Path(tmp),args.suite,args.cpus,mb,low)


if __name__=='__main__':
    main()
