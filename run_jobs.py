"""
run_jobs.py  -  step 3: run one or more Abaqus jobs, one after the other

    python run_jobs.py run_020:run3
    python run_jobs.py run_020_h107:h107 run_020_h080:h080 run_020_h045:h045      (a queue)
    python run_jobs.py run_020_t:t1 --cpus 8 --force

Run it from the project folder (the repo root), with any Python 3 (plain Python or "abq2024 python").
Each argument is  <run folder>:<job name>[:<input file>]. The input file is read from
<run folder>/model_info.json (written by build_model.py); give it explicitly for older run folders.

For every job it:
  1. loads the Intel Fortran compiler (ifortvars.bat, path in IFORTVARS below),
  2. runs  abq2024 job=<job> input=<input> user=<subroutine> cpus=<n> mp_mode=threads interactive ask_delete=OFF
     inside the run folder (the subroutine named in model_info.json, else wear_v2_1.for),
  3. checks the .sta file for "THE ANALYSIS HAS COMPLETED SUCCESSFULLY",
  4. appends start, end, duration and result to run_jobs_log.txt in the project folder.
A job whose .sta already says completed is skipped unless --force is given. A job with a .lck file
is skipped (another run is using it, or an old run crashed: delete the .lck if nothing is running).
While the queue runs, Windows is told not to go to sleep (it may still turn the screen off).
Options:  --cpus N (default 8)   --abaqus <command> (default abq2024)   --ifort <path to ifortvars.bat>
          --force   --dry   (print the commands without running them)
"""
import os, sys, json, time, subprocess, datetime

IFORTVARS = r'C:\Program Files (x86)\IntelSWTools\compilers_and_libraries_2020.0.166\windows\bin\ifortvars.bat'
ABAQUS = 'abq2024'
CPUS = 8
LOG = 'run_jobs_log.txt'


def keep_awake(on):
    """Ask Windows not to sleep while jobs run (ES_CONTINUOUS | ES_SYSTEM_REQUIRED)."""
    if os.name != 'nt':
        return
    try:
        import ctypes
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000001 if on else 0x80000000)
    except Exception:
        pass


def completed(folder, job):
    sta = os.path.join(folder, job + '.sta')
    return os.path.isfile(sta) and 'COMPLETED SUCCESSFULLY' in open(sta, errors='ignore').read()


def log(line):
    print(line)
    with open(LOG, 'a') as f:
        f.write(line + '\n')


def main(argv):
    cpus, abaqus, ifort, force, dry, jobs = CPUS, ABAQUS, IFORTVARS, False, False, []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == '--cpus': cpus = int(argv[i+1]); i += 1
        elif a == '--abaqus': abaqus = argv[i+1]; i += 1
        elif a == '--ifort': ifort = argv[i+1]; i += 1
        elif a == '--force': force = True
        elif a == '--dry': dry = True
        else: jobs.append(a)
        i += 1
    if not jobs:
        print(__doc__); return 1
    if os.name == 'nt' and not dry and not os.path.isfile(ifort):
        print('ifortvars.bat not found at:\n  %s\nset IFORTVARS at the top of run_jobs.py or use --ifort <path>' % ifort); return 1
    keep_awake(True)
    try:
        for spec in jobs:
            p = spec.split(':')
            if len(p) < 2:
                log('%s: write it as <run folder>:<job name>' % spec); continue
            folder, job = p[0], p[1]
            info = {}
            if os.path.isfile(os.path.join(folder, 'model_info.json')):
                info = json.load(open(os.path.join(folder, 'model_info.json')))
            inp = p[2] if len(p) > 2 else info.get('input')
            if not inp:
                cands = [f for f in os.listdir(folder) if f.startswith('tka_') and f.endswith('.inp')] if os.path.isdir(folder) else []
                inp = cands[0] if len(cands) == 1 else None
            if not inp:
                log('%s: input file not known, give it as %s:%s:<input file>' % (spec, folder, job)); continue
            inp = inp[:-4] if inp.endswith('.inp') else inp
            sub = info.get('subroutine', 'wear_v2_1.for')
            if not os.path.isfile(os.path.join(folder, inp + '.inp')):
                log('%s: %s.inp not found in %s' % (spec, inp, folder)); continue
            if not os.path.isfile(os.path.join(folder, sub)):
                log('%s: subroutine %s not found in %s' % (spec, sub, folder)); continue
            if os.path.isfile(os.path.join(folder, job + '.lck')):
                log('%s: %s.lck exists, skipped (delete it if no job is running)' % (spec, job)); continue
            if completed(folder, job) and not force:
                log('%s: already completed, skipped (use --force to run again)' % spec); continue
            run = '%s job=%s input=%s user=%s cpus=%d mp_mode=threads interactive ask_delete=OFF' % (abaqus, job, inp, sub, cpus)
            if os.name == 'nt':
                cmd = 'call "%s" intel64 >nul & cd /d "%s" && %s' % (ifort, os.path.abspath(folder), run)
            else:
                cmd = 'cd "%s" && %s' % (os.path.abspath(folder), run)
            if dry:
                print(cmd); continue
            t0 = time.time()
            log('%s  start %s in %s: %s' % (datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), job, folder, run))
            subprocess.call(cmd, shell=True)
            ok = completed(folder, job)
            log('%s  end   %s: %s after %.1f h' % (datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), job,
                                                    'COMPLETED' if ok else 'NOT COMPLETED, see %s.msg and %s.dat' % (job, job),
                                                    (time.time()-t0)/3600.0))
    finally:
        keep_awake(False)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
