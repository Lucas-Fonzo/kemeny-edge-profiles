"""Solve the pilot edge counts under the same exact implementation."""
from finish11 import *
extra=[m for m in range(56) if counts[m] and m not in target]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    assert sum(counts[extra])==64275988
    split()
    for m in extra:solve(m)
    say('pilot DONE')
