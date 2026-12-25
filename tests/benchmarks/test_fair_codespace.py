"""Stub executable only: no installations, meshes, network or cache reset."""
import os
import subprocess
from pathlib import Path
import pytest

SCRIPT=Path(__file__).resolve().parents[2]/'benchmarks/competitors/scripts/run_fair_codespace.sh'


@pytest.mark.parametrize('mode,optin,expected', [(None,False,0),('--preflight',False,0),('--run',False,2),('--run',True,0)])
def test_codespace_explicit_modes_and_base_python(tmp_path,mode,optin,expected):
    python=tmp_path/'python';log=tmp_path/'argv'
    python.write_text('#!/bin/sh\nprintf "%s\\n" "$@" >> "$CALL_LOG"\nexit 0\n');python.chmod(0o755)
    env={**os.environ,'CHILMESH_FAIR_PYTHON':str(python),'CALL_LOG':str(log)}
    env.pop('CHILMESH_RUN_BENCH',None)
    if optin: env['CHILMESH_RUN_BENCH']='1'
    argv=['bash',str(SCRIPT),'--manifest','frozen.json','--out',str(tmp_path/'out')]
    if mode: argv.append(mode)
    p=subprocess.run(argv,env=env,text=True,capture_output=True)
    assert p.returncode==expected,p.stderr
    if expected==0:
        args=log.read_text();assert 'fair-preflight' in args and 'frozen.json' in args
        assert ('fair-run' in args)==(mode=='--run')
    else: assert not log.exists()


def test_codespace_stops_on_failed_capability_preflight(tmp_path):
    python=tmp_path/'python';python.write_text('#!/bin/sh\nexit 1\n');python.chmod(0o755)
    p=subprocess.run(['bash',str(SCRIPT),'--run','--manifest','missing','--out',str(tmp_path/'out')],
        env={**os.environ,'CHILMESH_RUN_BENCH':'1','CHILMESH_FAIR_PYTHON':str(python)},capture_output=True)
    assert p.returncode==1


def test_codespace_serial_output_lock_and_evidence_archive(tmp_path):
    import tarfile
    python=tmp_path/'python';log=tmp_path/'argv';out=tmp_path/'out'
    python.write_text('#!/bin/sh\nprintf "%s\\n" "$@" >> "$CALL_LOG"\nif [ "$3" = fair-run ]; then\n mkdir -p "$7/evidence" "$7/attempts" "$7/raw"\n echo frozen > "$7/evidence/campaign.json"\n echo attempt > "$7/attempts/a.json"\n echo samples > "$7/raw/samples.json"\nfi\n')
    python.chmod(0o755)
    env={**os.environ,'CHILMESH_RUN_BENCH':'1','CHILMESH_FAIR_PYTHON':str(python),'CALL_LOG':str(log)}
    argv=['bash',str(SCRIPT),'--run','--manifest','immutable.json','--out',str(out)]
    (out/'.controller-lock').mkdir(parents=True)
    assert subprocess.run(argv,env=env,capture_output=True).returncode==1
    assert not log.exists()
    (out/'.controller-lock').rmdir()
    p=subprocess.run(argv,env=env,capture_output=True,text=True)
    assert p.returncode==0,p.stderr
    with tarfile.open(out/'evidence-archive.tar.gz') as archive:
        assert {'evidence/campaign.json','attempts/a.json','raw/samples.json'} <= set(archive.getnames())
    assert log.read_text().count('immutable.json')==2
    assert not (out/'.controller-lock').exists()


def _stub(tmp_path, body=''):
    python=tmp_path/'python';python.write_text('#!/bin/sh\nprintf "%s\\n" "$*" >> "$CALL_LOG"\n'+body+'exit 0\n');python.chmod(0o755)
    return python


def _env(tmp_path,python,**extra):
    env={**os.environ,'CHILMESH_FAIR_PYTHON':str(python),'CALL_LOG':str(tmp_path/'argv'),**extra}
    env.pop('CHILMESH_RUN_BENCH',None)
    env.update(extra)
    return env


def _calls(tmp_path):
    return [l for l in (tmp_path/'argv').read_text().splitlines() if l]


@pytest.mark.parametrize('mode,optin',[('--preflight',False),('--run',True)])
def test_codespace_sets_up_cgroups_before_preflight_and_run(tmp_path,mode,optin):
    python=_stub(tmp_path);out=tmp_path/'out'
    env=_env(tmp_path,python,**({'CHILMESH_RUN_BENCH':'1'} if optin else {}))
    p=subprocess.run(['bash',str(SCRIPT),mode,'--manifest','frozen.json','--out',str(out)],env=env,text=True,capture_output=True)
    assert p.returncode==0,p.stderr
    calls=_calls(tmp_path)
    assert calls[0]=='-m benchmarks.competitors.cgroups setup'
    assert 'fair-preflight' in calls[1] and ('fair-run' in calls[2] if optin else len(calls)==2)
    assert not any('frozen.json' in c for c in calls[:1])


def test_codespace_setup_failure_is_reported_and_preflight_still_decides(tmp_path):
    python=_stub(tmp_path,'[ "$3" = setup ] && exit 1\n')
    p=subprocess.run(['bash',str(SCRIPT),'--manifest','m.json','--out',str(tmp_path/'out')],env=_env(tmp_path,python),text=True,capture_output=True)
    assert 'cgroups setup failed' in p.stderr
    assert any('fair-preflight' in c for c in _calls(tmp_path))


def test_codespace_records_exit_codes_in_run_log(tmp_path):
    python=_stub(tmp_path,'[ "$3" = fair-run ] && exit 3\n');out=tmp_path/'out'
    p=subprocess.run(['bash',str(SCRIPT),'--run','--manifest','m.json','--out',str(out)],env=_env(tmp_path,python,CHILMESH_RUN_BENCH='1'),text=True,capture_output=True)
    assert p.returncode==3,p.stderr
    log=(out/'run.log').read_text()
    assert 'cgroups setup exit: 0' in log and 'preflight exit: 0' in log and 'fair-run exit: 3' in log
    assert log.index('setup exit')<log.index('preflight exit')<log.index('fair-run exit')


def test_codespace_prepare_mode_runs_setup_then_prepare_with_passthrough(tmp_path):
    python=_stub(tmp_path)
    p=subprocess.run(['bash',str(SCRIPT),'--prepare','--out-dir','D','--skip-netcdf','--mesh','Small.14'],env=_env(tmp_path,python),text=True,capture_output=True)
    assert p.returncode==0,p.stderr
    assert _calls(tmp_path)==['-m benchmarks.competitors.cgroups setup',
        '-m benchmarks.competitors.scripts.prepare_fair_campaign --out-dir D --skip-netcdf --mesh Small.14']


def test_codespace_prepare_mode_stops_when_setup_fails(tmp_path):
    python=_stub(tmp_path,'[ "$3" = setup ] && exit 1\n')
    p=subprocess.run(['bash',str(SCRIPT),'--prepare','--out-dir','D'],env=_env(tmp_path,python),text=True,capture_output=True)
    assert p.returncode==1 and 'cgroups setup failed' in p.stderr
    assert len(_calls(tmp_path))==1


def test_codespace_prepare_mode_returns_prepare_exit_code(tmp_path):
    python=_stub(tmp_path,'case "$2" in *prepare_fair_campaign) exit 4;; esac\n')
    p=subprocess.run(['bash',str(SCRIPT),'--prepare','--out-dir','D'],env=_env(tmp_path,python),text=True,capture_output=True)
    assert p.returncode==4


def test_codespace_passes_stop_early_and_skips_the_archive(tmp_path):
    python=_stub(tmp_path,'if [ "$3" = fair-run ]; then mkdir -p "$7/evidence" "$7/attempts"; fi\n');out=tmp_path/'out'
    p=subprocess.run(['bash',str(SCRIPT),'--run','--stop-early','--no-archive','--manifest','m.json','--out',str(out)],env=_env(tmp_path,python,CHILMESH_RUN_BENCH='1'),text=True,capture_output=True)
    assert p.returncode==0,p.stderr
    assert _calls(tmp_path)[-1].endswith('--stop-early') and (out/'attempts').is_dir()
    assert not (out/'evidence-archive.tar.gz').exists()


def test_codespace_unknown_argument_still_refused_outside_prepare(tmp_path):
    python=_stub(tmp_path)
    p=subprocess.run(['bash',str(SCRIPT),'--manifest','m','--out',str(tmp_path/'o'),'--skip-netcdf'],env=_env(tmp_path,python),text=True,capture_output=True)
    assert p.returncode==2 and 'unknown argument' in p.stderr
    assert not (tmp_path/'argv').exists()
