"""
HENDOS - HErmite N-body Dynamics Of Systems
Make a copy of Aarseth's NBODY6 for the benchmark, with full-precision
snapshots.

    python nbody6_patch.py <your nbody6 directory> <new directory>
    cd <new directory>/Ncode ; make

Your own NBODY6 is not touched: everything is done in the copy.

Why: NBODY6's snapshot file OUT3 (option KZ(3)) is in single precision,
which is not enough to measure energy errors. A binary of 10 au in a 1 pc
cluster has its two stars 5e-5 pc apart, and single precision only knows
positions of 1 pc to about 1e-7 pc - the binary's separation, and so its
binding energy, would be wrong by a few parts in a thousand, which swamps
anything we want to measure.

What is changed (two files; each change is checked before it is made):

  Ncode/output.f   the arrays OUTPUT fills for OUT3 (masses, positions and
                   velocities, with every KS pair, hierarchy and chain
                   resolved into its stars) become double precision, and
                   every time OUT3 is written the same stars are written
                   to a new text file OUT3D at full precision, in N-body
                   units:
                       # T NTOT NZERO  <time> <ntot> <nzero>
                       (time = TIME + TOFF, what the stars were predicted
                       to; TTOT can be the later block time)
                       NAME  M  X Y Z  VX VY VZ          (NTOT lines)
                       # CHAIN <nch>                     (if a chain is on)
                       NAME  M  X Y Z  VX VY VZ          (nch lines)
                   The chain members are written again with their own
                   names (from COMMON/CHREG), as OUT3 puts them in slots
                   whose names cannot always be trusted.
  Nchain/chdata.f  the chain members it returns to OUTPUT become double
                   precision too (they are the closest encounters, where
                   precision matters most).

OUT3 itself is then written in double precision too (unformatted), so
programs that read the usual OUT3 will not read this copy's.

bench.py (--nbody6) reads OUT3D; it is the only thing that does.
"""
import os
import shutil
import sys

# >>> CHANGE HERE if your NBODY6 differs: the exact lines that are changed
OUTPUT_DECL_OLD = ['      REAL*4  XS(3,NMAX),VS(3,NMAX),BODYS(NMAX),AS(20)\n',
                   '      REAL*4  XJ(3,6),VJ(3,6),BODYJ(6)\n']
OUTPUT_DECL_NEW = ['      REAL*8  XS(3,NMAX),VS(3,NMAX),BODYS(NMAX),AS(20)\n',
                   '      REAL*8  XJ(3,6),VJ(3,6),BODYJ(6)\n']
OUTPUT_DATA = '      DATA  FIRST,SECOND ,THIRD/.TRUE.,.TRUE.,.TRUE./\n'
OUTPUT_ANCHOR = '*       Split into WRITE (3) NTOT & WRITE (3) ..  if disc instead of tape.\n'
CHDATA_OLD = '      REAL*4  XJ(3,6),VJ(3,6),BODYJ(6)\n'
CHDATA_NEW = '      REAL*8  XJ(3,6),VJ(3,6),BODYJ(6)\n'

# added after the DATA statement of OUTPUT: a flag, and the chain names
# (COMMON/CHREG/ with its members renamed, as OUTPUT already has a CM)
OUTPUT_ADD_DECL = """\
*       HENDOS benchmark patch: full-precision snapshots on OUT3D.
      COMMON/CHREG/  TIMEC9,TMAX9,RMAXC9,CMCH9(10),NAMEC9(6),NSTEP9,
     &               KZ279,KZ309
      LOGICAL  FIRSTD
      SAVE  FIRSTD
      DATA  FIRSTD /.TRUE./
"""
# added just before OUT3 is written
OUTPUT_ADD_WRITE = """\
*       HENDOS benchmark patch: every star at full precision on OUT3D
*       (N-body units): NAME, M, X(3), XDOT(3) one per line, then the
*       chain members again under their own names. The time is TIME +
*       TOFF, the time the stars were predicted to: TTOT can still be the
*       block time when ADJUST has set TIME back to TADJ.
      IF (FIRSTD) THEN
          OPEN (UNIT=93,STATUS='UNKNOWN',FORM='FORMATTED',
     &          FILE='OUT3D')
          FIRSTD = .FALSE.
      END IF
      WRITE (93,960)  TIME + TOFF, NTOT, NZERO
  960 FORMAT ('# T NTOT NZERO ',1P,E25.16,2I10)
      DO 961 J = 1,NTOT
          WRITE (93,962)  NAME(J), BODYS(J), (XS(K,J),K=1,3),
     &                    (VS(K,J),K=1,3)
  961 CONTINUE
  962 FORMAT (I10,1P,7E25.16)
      IF (NCH.GT.0) THEN
          WRITE (93,963)  NCH
  963     FORMAT ('# CHAIN ',I10)
          DO 964 L = 1,NCH
              WRITE (93,962)  NAMEC9(L), BODYJ(L), (XJ(K,L),K=1,3),
     &                        (VJ(K,L),K=1,3)
  964     CONTINUE
      END IF
      CALL FLUSH(93)
*
"""


def fail(text):
    sys.exit('nbody6_patch: %s - nothing more done' % text)


def check_fixed_form(block, where):
    for line in block.splitlines():
        if line[:1] != '*' and len(line) > 72:
            fail('line too long for fixed form in %s: %r' % (where, line))


def patch_output(path, write=True):
    lines = open(path).readlines()
    if any('HENDOS benchmark patch' in l for l in lines):
        fail('%s is already patched' % path)
    for old, new in zip(OUTPUT_DECL_OLD, OUTPUT_DECL_NEW):
        if lines.count(old) != 1:
            fail('expected exactly one line %r in %s' % (old.strip(), path))
        lines[lines.index(old)] = new
    for name, anchor in (('DATA', OUTPUT_DATA), ('OUT3 comment', OUTPUT_ANCHOR)):
        if lines.count(anchor) != 1:
            fail('expected exactly one %s line %r in %s' % (name, anchor.strip(), path))
    for label in ('960', '961', '962', '963', '964'):
        if any(l[:5].strip() == label for l in lines):
            fail('statement label %s is already used in %s' % (label, path))
    if any('UNIT=93' in l or '(93,' in l for l in lines):
        fail('unit 93 is already used in %s' % path)
    check_fixed_form(OUTPUT_ADD_DECL, 'the declarations')
    check_fixed_form(OUTPUT_ADD_WRITE, 'the writer')
    i = lines.index(OUTPUT_DATA) + 1
    lines[i:i] = OUTPUT_ADD_DECL.splitlines(True)
    i = lines.index(OUTPUT_ANCHOR)
    lines[i:i] = OUTPUT_ADD_WRITE.splitlines(True)
    if write:
        open(path, 'w').writelines(lines)


def patch_chdata(path, write=True):
    lines = open(path).readlines()
    if lines.count(CHDATA_OLD) != 1:
        fail('expected exactly one line %r in %s' % (CHDATA_OLD.strip(), path))
    lines[lines.index(CHDATA_OLD)] = CHDATA_NEW
    if write:
        open(path, 'w').writelines(lines)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    src, dst = (os.path.abspath(os.path.expanduser(p)) for p in sys.argv[1:])
    for sub in ('Ncode/output.f', 'Nchain/chdata.f'):
        if not os.path.exists(os.path.join(src, sub)):
            fail('cannot find %s in %s (give the directory that holds Ncode and Nchain)'
                 % (sub, src))
    if os.path.exists(dst):
        fail('%s already exists: give a new directory (or rm -rf it)' % dst)
    # try both changes on the originals first (nothing written), so a
    # failure leaves no half-made copy behind
    patch_output(os.path.join(src, 'Ncode', 'output.f'), write=False)
    patch_chdata(os.path.join(src, 'Nchain', 'chdata.f'), write=False)
    shutil.copytree(src, dst, symlinks=True)
    # no old objects, executable or build log: make must rebuild everything
    for d in ('Ncode', 'Nchain', 'Chain'):
        dd = os.path.join(dst, d)
        if os.path.isdir(dd):
            for f in os.listdir(dd):
                if f.endswith('.o') or f in ('nbody6', 'nbody6.exe', 'make.log'):
                    os.remove(os.path.join(dd, f))
    patch_output(os.path.join(dst, 'Ncode', 'output.f'))
    patch_chdata(os.path.join(dst, 'Nchain', 'chdata.f'))
    for sub in ('Ncode/output.f', 'Nchain/chdata.f'):
        if 'REAL*8  XJ(3,6)' not in open(os.path.join(dst, sub)).read():
            fail('the patch did not take in %s' % sub)
    print('Patched copy of NBODY6 in %s' % dst)
    print('Now build it:   cd %s/Ncode ; make' % dst)
    print('and give bench.py  --nbody6 %s/Ncode/nbody6' % dst)


if __name__ == '__main__':
    main()
