import verify as v
from pathlib import Path
import tempfile,gzip
b=bytearray(gzip.decompress(Path('NR.u64le.gz').read_bytes()))
a=v.read('NR.u64le.gz',v.DATA_HASH)
with tempfile.TemporaryDirectory() as t:
    p=Path(t)/'test.gz'
    b[0]^=1
    p.write_bytes(gzip.compress(b,compresslevel=1))
    try: v.read(p,v.DATA_HASH)
    except ValueError as ex: print('PASS rejected one-bit change:',ex)
    else: raise AssertionError
try: v.check(a,v.pack(a),(v.RESULT[0]-1,v.RESULT[1]))
except ValueError as ex:
    if str(ex)!='peak':raise
    print('PASS rejected peak reduced by one unit')
else: raise AssertionError
