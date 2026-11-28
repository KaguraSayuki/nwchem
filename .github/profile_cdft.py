"""Instrument the jarv1 SCF on the temporary profiling branch."""
from pathlib import Path
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict


def replace1(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new)


def timed(source, start, end, name):
    begin = source.index(start)
    stop = source.index(end, begin) + len(end)
    return (source[:begin] + "      profile_clock = util_wallsec()\n"
            + source[begin:stop] + "\n"
            + f"      if (me.eq.0) write(6,'(a,f15.7)') 'P_{name} ',\n"
            + "     &     util_wallsec()-profile_clock" + source[stop:])


src = Path("src/nwdft")
scf = src / "scf_dft/dft_scf.F"
util = src / "scf_dft/cdft_util.F"
exchange = src / "xc/xc_getv.F"
grid = src / "xc/xc_getvxc.F"
base = "be3ca06d848c13a75d231afc7b1392a92f0e02bf"


def instrument(version):
    commit = base if version == "original" else "HEAD"
    for path in [scf, util, exchange, grid]:
        source = subprocess.check_output(["git", "show", f"{commit}:{path}"], text=True)
        if path == scf:
            source = replace1(source, "      double precision time1,time2",
                              "      double precision profile_clock\n      double precision time1,time2")
            source = replace1(source, "      start_wall = util_wallsec()",
                              "      if (me.eq.0.and.lcdft) write(6,*) 'BEGIN_CDFT_PROFILE'\n      start_wall = util_wallsec()")
            source = timed(source, "      call dft_fockbld(", "g_dens_fde,eelec)", "FOCK")
            source = timed(source, "         call dft_diagn(", "oprint_conv_details,istep_cosmo_vem)", "DIAG")
            if version == "original":
                source = timed(source, "       call cdft_deriv(", "g_tmp, fddl)", "DERIV")
            else:
                source = timed(source, "       do i = 1, nconstr\n          population = ga_ddot(",
                               "grad_constr(i) + population\n       enddo", "POP")
                source = timed(source, "            call dfill(nconstr*nconstr,zero", "nconstr*nconstr,'+')", "HESS")
        if path == exchange:
            source = replace1(source, "      double precision time1_2e,time2_2e",
                              "      double precision profile_clock\n      double precision time1_2e,time2_2e")
            source = timed(source, "               call fock_2e(geom, AO_bas_han, 4, jfac, kfac,",
                           "g_d(1), g_jk(1), .false.)", "JK")
        if path == grid:
            decl = re.search(r"^      double precision .*time1_xc.*$", source, re.M)[0]
            source = replace1(source, decl, "      double precision profile_clock\n" + decl)
            source = timed(source, "           call grid_quadv0(rtdb, g_dens, g_truevxc,",
                           "Exc, dbl_mb(itmat))", "GRID")
        path.write_text(source)


def measure(case_type, ranks):
    deck = Path("QA/tests/cdft_jarv1/cdft_jarv1.nw").read_text()
    if case_type == "semidirect":
        deck = replace1(deck, "\n direct\n", "\n semidirect memsize 51200000 filesize 0\n")
        deck = replace1(deck, "start cdft456", "start cdft456\nmemory 1400 mb")
    with tempfile.TemporaryDirectory() as scratch:
        Path(scratch, "profile.nw").write_text(deck)
        proc = subprocess.run(["mpirun", "-np", str(ranks+1), os.environ["NWCHEM_EXECUTABLE"], "profile.nw"],
                              cwd=scratch, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(proc.stdout[-6000:])
    out = proc.stdout.rsplit("BEGIN_CDFT_PROFILE", 1)[1]
    times = defaultdict(list)
    for label, seconds in re.findall(r"^P_(\w+)\s+([\d.]+)", out, re.M):
        times[label].append(float(seconds))
    assert all(times[k] for k in ["FOCK", "JK", "GRID", "DIAG"])
    energy = float(re.search(r"Total DFT energy\s*=\s*([-+.0-9]+)", out)[1])
    assert abs(energy + 553.777990829529) < 1e-6, energy
    spins = re.search(r"CDFT final multipliers\s*\n((?:\s*\d+\s+[-+.0-9]+\s*\n){4})", out)
    v = [float(row.split()[1]) for row in spins[1].strip().splitlines()]
    assert abs(v[0]-v[2]-0.2836371476)<1e-4 and abs(v[1]-v[3]+0.2235750796)<1e-4
    wall = float(re.search(r"Task\s+times.*?wall:\s*([.0-9]+)s", out)[1])
    print("PROFILE", json.dumps(dict(mode=case_type, ranks=ranks, energy=energy, wall=wall,
          seconds={k:round(sum(vals),4) for k,vals in times.items()},
          calls={k:len(vals) for k,vals in times.items()})), flush=True)


if sys.argv[1] == "instrument":
    instrument(sys.argv[2])
else:
    measure(sys.argv[2], int(sys.argv[3]))
