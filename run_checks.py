#!/usr/bin/env python3
"""Re-run PPRNS mathematical checks and comparisons in isolated temp dirs.

Only standard-library Python 3 is needed for Python tests. No external data.
"""
from __future__ import annotations
import argparse, json, platform, shutil, subprocess, sys, tempfile, time
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full',action='store_true',help='full signed-pair and original-sized timing campaigns')
    ap.add_argument('--run-cpp',action='store_true',help='execute C++17 top-digit timing as well as syntax check')
    args=ap.parse_args()
    out=ROOT/'run_results'
    out.mkdir(parents=True,exist_ok=True)
    audits=[
        ('audits/test_reference_core.py',['--full'] if args.full else []),
        ('audits/verify_mul_channel_counts.py',[]),
        ('audits/prior_independent_audit.py',[]),
        ('audits/verify_prns_v628.py',[]),
        ('audits/verify_prns_v628_independent.py',[]),
        ('audits/verify_prns_v629_mul_scale_independent.py',[]),
        ('audits/audit_adaptive_cert.py',[]),
        ('audits/replicate_selected_averages.py',[]),
        ('audits/verify_pprns_precision_v631.py',[]),
        ('benchmarks/verify_pprns_scale_bit_v632.py',[]),
        ('benchmarks/benchmark_scale_cost_v632.py',['--n','480' if args.full else '60','--repeats','5' if args.full else '2']),
        ('benchmarks/benchmark_full_add_sub_v633.py',['--n','300','--repeats','5'] if args.full else ['--quick']),
    ]
    results=[]
    with tempfile.TemporaryDirectory(prefix='pprns_tocs_recheck_') as td:
        temp=Path(td)
        for name in ['src','audits','benchmarks']:
            shutil.copytree(ROOT/name,temp/name,ignore=shutil.ignore_patterns('__pycache__','*.json','*.csv','*.log','*.o','*.exe'))
        for script,options in audits:
            start=time.monotonic()
            p=subprocess.run([sys.executable,str(temp/script),*options],cwd=temp,text=True,
                             stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300)
            name=Path(script).stem
            (out/(name+'_latest.log')).write_text(p.stdout)
            results.append(dict(task=script,status='PASS' if p.returncode==0 else 'FAIL',
                                seconds=round(time.monotonic()-start,3),args=options))
            print(f'{name}: {results[-1]["status"]}',flush=True)
            if p.returncode:
                (out/'summary_latest.json').write_text(json.dumps({'results':results},indent=2)+'\n')
                raise SystemExit(p.returncode)
        gen=out/'generated_latest';gen.mkdir(exist_ok=True)
        for p in list((temp/'audits').glob('*.json'))+list((temp/'benchmarks').glob('*.json'))+list((temp/'audits').glob('*.csv'))+list((temp/'benchmarks').glob('*.csv')):
            shutil.copyfile(p,gen/p.name)
        cpp=ROOT/'benchmarks'/'benchmark_pprns_subblocks_cpp.cpp'
        if shutil.which('g++'):
            p=subprocess.run(['g++','-std=c++17','-O3','-fsyntax-only',str(cpp)],
                             text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            results.append(dict(task='C++17 syntax check',status='PASS' if p.returncode==0 else 'FAIL'))
            if args.run_cpp and not p.returncode:
                exe=temp/'top_digit_benchmark'
                comp=subprocess.run(['g++','-std=c++17','-O3',str(cpp),'-o',str(exe)],
                                    capture_output=True,text=True)
                if not comp.returncode:
                    with (out/'cpp_top_digit_latest.log').open('w') as fh:
                        trial=subprocess.run([str(exe)],stdout=fh,stderr=subprocess.STDOUT,timeout=300)
                    results.append(dict(task='C++17 top-digit benchmark',status='PASS' if trial.returncode==0 else 'FAIL'))
                else:
                    results.append(dict(task='C++17 top-digit compilation',status='FAIL',details=comp.stderr))
        else:
            results.append(dict(task='C++17 syntax check',status='SKIPPED',details='g++ unavailable'))
    summary={'manuscript':'PPRNS v6.56','python':platform.python_version(),
             'platform':platform.platform(),'full_mode':args.full,
             'all_completed':all(r['status'] in ('PASS','SKIPPED') for r in results),
             'results':results}
    (out/'summary_latest.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({'all_completed':summary['all_completed'],'tasks':len(results)},indent=2))
    if not summary['all_completed']:
        raise SystemExit(1)

if __name__=='__main__':
    main()
