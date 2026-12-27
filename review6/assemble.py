from pathlib import Path
import hashlib
p=Path(__file__).parent
with (p/'family.bin').open('wb') as f:
 for i in range(7):f.write((p/f'family.part{i}').read_bytes())
assert hashlib.sha256((p/'family.bin').read_bytes()).hexdigest()=='ee86653433aae34fecd3a30375083b86165fef07ead6b4bd1518ac44383ce2fe'
