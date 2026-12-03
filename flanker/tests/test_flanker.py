import os
import shutil
import subprocess

import pytest

from flanker import flanker


cwd = os.getcwd()
data_dir = 'flanker/tests/data'  # Test from project root

def run(cmd, cwd=cwd, check=True):  # Helper for CLI testing
    return subprocess.run(cmd,
                          cwd=cwd,
                          shell=True,
                          check=check,
                          universal_newlines=True,
                          stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE)

def test_default():
	run('flanker -i test.fasta -g blaKPC-2 -w 100', cwd=data_dir)
	run('ls *flank.fasta',cwd=data_dir)
	run('rm -f *flank.fasta *_resfinder', cwd=data_dir)

@pytest.mark.parametrize(("option", "expected_option"), [
    ("--min_id", "--minid"),
    ("--min_cov", "--mincov"),
])
def test_invalid_abricate_threshold(tmp_path, option, expected_option):
    shutil.copyfile(os.path.join(data_dir, "wonky_header.fasta"),
                    tmp_path / "input.fasta")
    result = run(f"flanker -i input.fasta -g blaKPC-2 {option} 101",
                 cwd=tmp_path, check=False)

    assert result.returncode != 0
    assert f"{expected_option} must be between" in result.stderr
    assert not (tmp_path / "input.fasta_resfinder").exists()

def test_mm():
	run('flanker -i test.fasta -g blaKPC-2 blaKPC-3 -m mm -w 100', cwd=data_dir)
	run('ls *flank.fasta',cwd=data_dir)
	run('rm -f *flank.fasta *_resfinder', cwd=data_dir)

def test_circ_inc():
	run('flanker -i test.fasta -g blaKPC-2 -w 100 -circ -inc', cwd=data_dir)
	run('ls *flank.fasta',cwd=data_dir)
	run('rm -f *flank.fasta *_resfinder', cwd=data_dir)

def test_cluster():
	run('flanker -i test.fasta -g blaKPC-2 -w 100 -cl', cwd=data_dir)
	run('ls out*',cwd=data_dir)
	run('rm -f  *_resfinder out*', cwd=data_dir)

def test_salami():
	run('flanker -i test.fasta -g blaKPC-2 -wstop 200 -wstep 100 -m sm', cwd=data_dir)
	run('ls *flank.fasta',cwd=data_dir)
	run('rm -f *flank.fasta *_resfinder', cwd=data_dir)

def test_cm():
	run('flanker -i test.fasta -g blaKPC-x -w 100 -cm', cwd=data_dir)
	run('ls *flank.fasta',cwd=data_dir)
	run('rm -f *flank.fasta *_resfinder', cwd=data_dir)

def test_wonky_header():
	run('flanker -i wonky_header.fasta -g blaKPC-2 -w 100', cwd=data_dir)
	run('ls *flank.fasta',cwd=data_dir)
	run('rm -f *flank.fasta *_resfinder', cwd=data_dir)

def test_nonexistent():
	with pytest.raises(subprocess.CalledProcessError):  # FileNotFoundError underneath
		run('flanker -i nonexistent.fasta -g blaKPC-2 -wstop 200 -wstep 100 -m sm', cwd=data_dir)
		run('ls *flank.fasta',cwd=data_dir)
		run('rm -f *flank.fasta *_resfinder', cwd=data_dir)

def test_empty():
	with pytest.raises(subprocess.CalledProcessError):  # AssertionError underneath
		run('flanker -i empty.fasta -g blaKPC-2 -wstop 200 -wstep 100 -m sm', cwd=data_dir)
		run('ls *flank.fasta',cwd=data_dir)
		run('rm -f *flank.fasta *_resfinder', cwd=data_dir)
