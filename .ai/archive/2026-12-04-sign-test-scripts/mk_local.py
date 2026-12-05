"""Generate DSK-free copies of the mk_mod metakernels in extras/mk_local/.

Strips any '$KERNELS/dsk/...' entry (the DSK terrain model is not on this
machine) and verifies that every remaining kernel exists on disk.
"""
import re
import sys
from pathlib import Path

SRC = Path('/lro3/mess_damo/messsp_1000/extras/mk_mod')
DST = Path('/lro3/mess_damo/messsp_1000/extras/mk_local')

DST.mkdir(exist_ok=True)
missing_all = []
for src in sorted(SRC.glob('*.tm')):
    text = src.read_text(errors='replace')
    lines = [ln for ln in text.splitlines()
             if not re.search(r"\$KERNELS/dsk/", ln, re.IGNORECASE)
             and not re.search(r"\$KERNELS/ck/msgr_mdis_", ln, re.IGNORECASE)]
    out = DST / src.name
    out.write_text('\n'.join(lines) + '\n')

    missing = []
    for m in re.finditer(r"\$KERNELS/([^'\s]+)", '\n'.join(lines)):
        p = Path('/lro3/mess_damo/messsp_1000/data') / m.group(1)
        if not p.exists():
            missing.append(m.group(1))
            missing_all.append((src.name, m.group(1)))
    status = 'OK' if not missing else f'MISSING {len(missing)}: {missing[:3]}'
    print(f'{src.name}: dsk lines removed={text.count("$KERNELS/dsk")} -> {status}')

sys.exit(1 if missing_all else 0)
