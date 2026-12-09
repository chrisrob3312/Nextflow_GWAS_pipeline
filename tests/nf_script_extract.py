#!/usr/bin/env python3
"""Pull the script block of one Nextflow process out of a module file, as the task would run it.

  nf_script_extract.py <main.nf> <PROCESS> <out file> [name=value ...]

Each ${name} in the block is replaced by its value (names not given are left as they are and reported),
then Groovy string escapes are undone (\\$ -> $, \\\\ -> \\). For testing a process's inline R or Python
without Nextflow (not installed here). Used by tests/test_coloc_divergence.sh.
"""
import re
import sys

src, proc, out = sys.argv[1], sys.argv[2], sys.argv[3]
values = dict(a.split('=', 1) for a in sys.argv[4:])
text = open(src).read()
m = re.search(r'^process\s+' + re.escape(proc) + r'\s*\{', text, re.M)
if not m:
    sys.exit(f"no process {proc} in {src}")
body = text[m.end():]
s = body.index('script:')
q1 = body.index('"""', s) + 3
q2 = body.index('"""', q1)
block = body[q1:q2]
left = set()


def sub(mm):
    k = mm.group(1)
    if k in values:
        return values[k]
    left.add(k)
    return mm.group(0)


block = re.sub(r'(?<!\\)\$\{([^}]+)\}', sub, block)
block = block.replace('\\$', '$').replace('\\\\', '\\')
open(out, 'w').write(block)
if left:
    print("not substituted: " + ", ".join(sorted(left)), file=sys.stderr)
