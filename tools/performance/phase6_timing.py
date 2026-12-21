#!/usr/bin/env python3
"""Replay a phase 6 directory with wall timers in a disposable tickets build."""
import argparse
import csv
from datetime import datetime
import json
import os
import shutil
from pathlib import Path
from statistics import median
import subprocess as sp
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
REVISION = 'e1788393b3d5f35ce5a334f4f4cbe5f0721f77f9'

HEADER = r"""
#include <chrono>
#include <cstdio>
namespace timing {
using Clock = std::chrono::steady_clock;
inline double now() {
    return std::chrono::duration<double>(Clock::now().time_since_epoch()).count();
}
inline void report(const char* metric,double value) {
    std::fprintf(stderr,"\nTIMING %s %.9f\n",metric,value);
}
struct alignas(64) Worker { double generate=0, pop=0, push=0; };
}
"""


def instrument(src):
    # Only touch the pinned archive. Stop on any ambiguous insertion point.
    def edit(name, replacements):
        path = src/'source'/name
        text = path.read_text()
        for key, value in replacements:
            if text.count(key)!=1:
                raise RuntimeError(f'Unexpected {name} anchor {key}')
            text = text.replace(key,value)
        path.write_text(HEADER+text)

    edit('radiSeqSimulator.cpp', [
        ('        transaction.commit(std::move(manifest));', '''        const auto commit_start=timing::now();
        transaction.commit(std::move(manifest));
        timing::report("commit",timing::now()-commit_start);'''),
        ('    if(from_sdd) {\n        std::cout', '''    const double layout_start=timing::now();
    if(from_sdd) {
        std::cout'''),
        ('    parameters.finalize_simulation_mode', '''    timing::report("layout",timing::now()-layout_start);
    parameters.finalize_simulation_mode'''),
        ('    const auto identity=radiseq::reference_identity', '''    const double identity_start=timing::now();
    const auto identity=radiseq::reference_identity'''),
        ('    parameters.set_reference_identity(identity.dump());', '''    parameters.set_reference_identity(identity.dump());
    timing::report("identity",timing::now()-identity_start);'''),
        ('    char* genomeTemplate_data =', '''    const double template_start=timing::now();
    char* genomeTemplate_data ='''),
        ('    const bool edit_maps=', '''    timing::report("template_index",timing::now()-template_start);
    const bool edit_maps='''),
        ('        bulk_cell_sequencing(parameters,', '''        const double bulk_start=timing::now();
        bulk_cell_sequencing(parameters,'''),
        ('        std::cout<<"\\n Bulk-cell sequencing of cells are now complete.', '''        timing::report("bulk",timing::now()-bulk_start);
        std::cout<<"\\n Bulk-cell sequencing of cells are now complete.'''),
    ])
    edit('run_integrity.cpp', [
        ('    for(const auto& p:files) {check_interrupted();sync_regular_file(p);}', '''    double fastq_sync=0;
    for(const auto& p:files) {
        check_interrupted();
        const auto t=timing::now();
        sync_regular_file(p);
        if(p.extension()==".fastq") fastq_sync+=timing::now()-t;
    }
    timing::report("fastq_sync",fastq_sync);'''),
    ])
    edit('sequencing.cpp', [
        ('#include <fstream>', '''#include <fstream>
#include <fcntl.h>
#include <cstdlib>'''),
        ('    std::ofstream plain;', '''    std::ofstream plain;
    int hint_fd=-1;
    off64_t submitted=0,bytes=0;
    double hint_seconds=0,stream_seconds=0,link_seconds=0,unlink_seconds=0;
    unsigned hints=0;'''),
        ('            ::close(fd);plain.open(part,std::ios::binary);', '''            const auto* mode=std::getenv("RADISEQ_DIAG_WRITEBACK");
            if(mode && *mode=='1') hint_fd=fd;
            else ::close(fd);
            plain.open(part,std::ios::binary);'''),
        ('            if(!plain){std::remove(part.c_str());', '''            if(!plain){if(hint_fd>=0)::close(hint_fd);std::remove(part.c_str());'''),
        ('    ~FastqWriter(){if(file)', '    ~FastqWriter(){if(hint_fd>=0)::close(hint_fd);if(file)'),
        ('if(!plain)throw std::runtime_error("FASTQ write failed");return;}', '''if(!plain)throw std::runtime_error("FASTQ write failed");
            bytes+=record.size();
            // Submit complete 32 MiB ranges without a wait flag. Preserve
            // stream close, exclusive publication and the transaction fsync.
            constexpr off64_t chunk=32LL*1024*1024;
            if(hint_fd>=0 && bytes-submitted>=chunk) {
                const auto start=timing::now();
                if(::sync_file_range(hint_fd,submitted,chunk,SYNC_FILE_RANGE_WRITE)!=0)
                    throw std::runtime_error(std::string("sync_file_range failed: ")+std::strerror(errno));
                hint_seconds+=timing::now()-start;
                submitted+=chunk;
                ++hints;
            }
            return;}'''),
        ('    void close(){\n        if(file)', '''    void close(){
        const auto start=timing::now();
        if(file)'''),
        ('        if(::link(part.c_str(),path.c_str())', '''        if(hint_fd>=0) {
            const int fd=hint_fd; hint_fd=-1;
            if(::close(fd)!=0) throw std::runtime_error("Writeback descriptor close failed");
        }
        const auto after_close=timing::now();
        stream_seconds=after_close-start;
        if(::link(part.c_str(),path.c_str())'''),
        ('        if(std::remove(part.c_str())!=0)', '''        const auto after_link=timing::now();
        link_seconds=after_link-after_close;
        if(std::remove(part.c_str())!=0)'''),
        ('        part.clear();', '''        unlink_seconds=timing::now()-after_link;
        part.clear();'''),
        ('    void close(){\n        const auto start=timing::now();', '''    void timings(const std::string& mate) const {
        auto report=[&](const char* key,double x){timing::report((mate+key).c_str(),x);};
        report("_close",stream_seconds);
        report("_link",link_seconds);
        report("_unlink",unlink_seconds);
        report("_hint",hint_seconds);
        report("_requests",hints);
        report("_bytes",bytes);
    }
    void close(){
        const auto start=timing::now();'''),
        ('    const auto allocations = allocate_bulk', '''    timing::report("engine_setup",timing::now()-setup_start);
    const auto allocations = allocate_bulk'''),
        ('    SequencingEngine engine(p,genomes,pool);\n    timing::report', '''    const auto setup_start=timing::now();
    SequencingEngine engine(p,genomes,pool);
    timing::report'''),
        ('    r1.close(); if (r2) r2->close();\n    report_fastq_output.push_back', '''    const auto close_start=timing::now();
    r1.close(); if (r2) r2->close();
    timing::report("writer_close",timing::now()-close_start);
    report_fastq_output.push_back'''),
        ('    timing::report("writer_close",timing::now()-close_start);', '''    timing::report("writer_close",timing::now()-close_start);
    if(!r2) throw std::runtime_error("Expected paired-end output");
    r1.timings("r1"); r2->timings("r2");'''),
        ('        auto launch_workers=[&] {', '''        std::vector<timing::Worker> timers(threads);
        double writer_pop=0, writer_write=0, credit_wait=0;
        const auto pipeline_start=timing::now();
        auto launch_workers=[&] {'''),
        ('                while (!failed.load() && work.pop(job)) {', '''                auto& t=timers[worker];
                while (!failed.load()) {
                    const auto before=timing::now();
                    const bool received=work.pop(job);
                    const auto begin=timing::now();
                    t.pop+=begin-before;
                    if (!received) break;'''),
        ('                    // No output block needs', '''                    t.generate+=timing::now()-begin;
                    // No output block needs'''),
        ('                    if (!output.push(std::move(block))) break;', '''                    const auto push=timing::now();
                    if (!output.push(std::move(block))) break;
                    t.push+=timing::now()-push;'''),
        ('                    while (!failed.load() && output.pop(block)) {', '''                    while (!failed.load()) {
                        const auto pop=timing::now();
                        const bool received=output.pop(block);
                        writer_pop+=timing::now()-pop;
                        if (!received) break;
                        if (!config.preserve_block_order) throw std::runtime_error("Ordered writer required");'''),
        ('                            out1.write(it->second.r1);', '''                            const auto write_start=timing::now();
                            out1.write(it->second.r1);'''),
        ('                            generated+=it->second.generated;', '''                            writer_write+=timing::now()-write_start;
                            generated+=it->second.generated;'''),
        ('                            if (!credits.pop(credit)) return;', '''                            const auto wait=timing::now();
                            if (!credits.pop(credit)) return;
                            credit_wait+=timing::now()-wait;'''),
        ('        const auto memory=budget.stats();', '''        timing::report("pipeline",timing::now()-pipeline_start);
        timing::report("writer_pop",writer_pop);
        timing::report("writer_write",writer_write);
        timing::report("credit_wait",credit_wait);
        timing::Worker sum;
        for(const auto& t:timers) {
            sum.generate+=t.generate; sum.pop+=t.pop; sum.push+=t.push;
        }
        timing::report("worker_generate",sum.generate/threads);
        timing::report("worker_pop",sum.pop/threads);
        timing::report("worker_push",sum.push/threads);
        const auto memory=budget.stats();'''),
    ])


def build(src, jobs):
    archive = src/'src.tar'
    sp.run(['git','archive','-o',archive,REVISION,'source','include','Makefile.native'],
           cwd=ROOT,check=True)
    sp.run(['tar','-xf',archive,'-C',src],check=True)
    instrument(src)
    sp.run(['make','-s','-C',src,'-f','Makefile.native',f'-j{jobs}','CXX=g++','PERF=lto','all'],check=True)
    return src/'objects-native/lto/RadiSeq'


def replay(root, exe, trials, meta, output, suite, compare=False):
    sys.path.insert(0,str(suite.resolve()))
    import adapters
    import bench
    if bench.digest(root/'synthetic.fa') != meta['reference_sha256']:
        raise ValueError('Synthetic reference differs from original experiment')
    n = int(meta['cpus'])
    cpus = meta['cpu_order'][:n]
    if n<5 or len(cpus)!=n or not set(cpus).issubset(os.sched_getaffinity(0)):
        raise ValueError('Use the original host with a phase 6 run of at least 5 CPUs')
    spec = dict(exe=exe,data=str(ROOT/'radiSeqData'))
    rows = []
    methods = ('plain','writeback') if compare else ('plain',)
    schedule = [(trial,method) for i,trial in enumerate(trials)
                for method in (methods if i%2 else methods[::-1])]
    if shutil.disk_usage(output).free < int(trials[0]['fastq_bytes'])+6*(root/'synthetic.fa').stat().st_size:
        raise ValueError('Insufficient free space for one trial')
    for trial,method in schedule:
        rep, seed = int(trial['repeat']), int(trial['seed'])
        with tempfile.TemporaryDirectory(dir=output) as d:
            work = Path(d)/'payload'
            work.mkdir()
            argv, env = adapters.command('dev',spec,root,work,n,seed,meta['options'])
            env.update(RADISEQ_QUALITY_SAMPLER='indexed',RADISEQ_BASE_CALL=meta['base_call_method'],
                       RADISEQ_REVERSE_COMPLEMENT='avx2')
            cmd = ['taskset','-c',','.join(map(str,cpus)),*argv]
            log = output/f'{method}-{rep}.log'
            env['RADISEQ_DIAG_WRITEBACK']='1' if method=='writeback' else '0'
            # Match the original bench.py launch and wait4 measurement.
            stats=bench.measure(cmd,work,env,log,3600)
            elapsed=stats['wall_s']
            if stats['exit_code']:
                raise RuntimeError(f'{method} pass {rep} failed. Inspect {log}\n'+log.read_text()[-500:])
            hashes = [bench.digest(path) for path in sorted(work.rglob('*.fastq'))]
            if hashes!=[trial['r1_sha256'],trial['r2_sha256']]:
                raise ValueError(f'FASTQ mismatch for seed {seed}')
            values = {}
            for line in log.read_text().splitlines():
                if line.startswith('TIMING '):
                    _,key,value = line.split()
                    if key in values:
                        raise ValueError('Expected one bulk cell')
                    values[key] = float(value)
            required = {'layout','identity','template_index','bulk','pipeline','worker_generate',
                        'worker_push','worker_pop','writer_write','writer_pop','credit_wait','engine_setup','writer_close',
                        'fastq_sync','commit'}
            required.update(f'{mate}_{key}' for mate in ('r1','r2') for key in
                            ('close','link','unlink','hint','requests','bytes'))
            if set(values)!=required or not 0<values['pipeline']<=values['bulk']<=elapsed:
                raise ValueError(f'Incomplete timing for seed {seed}')
            if values['r1_bytes']+values['r2_bytes'] != int(trial['fastq_bytes']):
                raise ValueError('Unexpected output size')
            for mate in ('r1','r2'):
                expected = int(values[mate+'_bytes'])//(32*1024*1024) if method=='writeback' else 0
                if values[mate+'_requests']!=expected:
                    raise ValueError(f'Unexpected writeback count for {method} {mate}')
            speed = int(trial['pairs'])*300/elapsed/1e6
            rows.append(dict(repeat=rep,seed=seed,method=method,wall=elapsed,mbps=speed,cpu_s=stats["cpu_s"],**values))
            print(f'{method:9} pass {rep}  {elapsed:.3f} s  both FASTQ hashes matched',flush=True)
    with (output/'timing.csv').open('x',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    timed={m:[r for r in rows if r['method']==m and r['repeat']] for m in methods}
    def med(m,name):
        return median(r[name] for r in timed[m])
    print('Diagnostic medians in ms, warmup excluded. Nested intervals overlap.')
    print(f'{"operation":18}',*(f'{m:>11}' for m in methods))
    for key in ('wall','layout','identity','template_index','bulk','engine_setup','pipeline',
                'worker_generate','worker_pop','worker_push','writer_write','writer_pop',
                'credit_wait','r1_hint','r2_hint','writer_close','r1_close','r2_close',
                'r1_link','r2_link','r1_unlink','r2_unlink','commit','fastq_sync'):
        print(f'{key:18}',*(f'{1000*med(m,key):11.3f}' for m in methods))
    if compare:
        count = len(timed['plain'])
        wins = sum(a['wall']>b['wall'] for a,b in zip(timed['plain'],timed['writeback']))
        delta = 100*(med('writeback','mbps')/med('plain','mbps')-1)
        print(f"Instrumented Mbp/s     {med('plain','mbps'):8.2f}    {med('writeback','mbps'):8.2f}")
        print(f'Writeback won {wins}/{count} matched rounds. Median throughput change {delta:+.2f}%.')
        if not any(r['r1_requests']+r['r2_requests'] for r in timed['writeback']):
            print('WARNING: No 32 MiB writeback ranges. This is a smoke check only.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',nargs='?',type=Path)
    p.add_argument('--compare-writeback',action='store_true',
                   help='Alternate the baseline with Linux writeback requests every 32 MiB per mate')
    p.add_argument('--repeats',type=int,default=3)
    p.add_argument('--suite',type=Path,default=Path(os.environ.get('SUITE',Path.home()/'Downloads/RadiSeq-Bench')))
    p.add_argument('--jobs',type=int,default=6)
    args=p.parse_args()
    if args.repeats<1 or args.jobs<1:
        p.error('Set positive repetitions and build jobs')
    root=args.results
    if root is None:
        candidates=(ROOT/'integration-results').glob('phase6-*/trials.csv')
        latest=max(candidates,key=lambda f:f.stat().st_mtime_ns,default=None)
        if latest is None:
            p.error('Pass the original phase 6 results directory')
        root=latest.parent
    root=root.resolve()
    meta=json.loads((root/'experiment.json').read_text())
    with (root/'trials.csv').open() as f:
        trials=sorted((r for r in csv.DictReader(f) if r['stage']=='tickets'),
                      key=lambda r:int(r['repeat']))[:args.repeats+1]
    if len(trials)<2 or int(trials[0]['repeat'])!=0:
        p.error('Expected tickets warmup plus at least one timed run')
    if not (args.suite/'bench.py').is_file():
        p.error('Set SUITE to the RadiSeq-Bench v1.1 folder')
    output=root/datetime.now().strftime('timing-%Y%m%d-%H%M%S-%f')
    output.mkdir()
    print('Diagnostic output',output,flush=True)
    with tempfile.TemporaryDirectory(dir=output) as folder:
        exe=build(Path(folder),args.jobs)
        replay(root,exe,trials,meta,output,args.suite,args.compare_writeback)


if __name__=='__main__':
    main()
