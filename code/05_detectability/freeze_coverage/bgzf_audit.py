"""Preserve contiguous BGZF coverage and reconstruct lines over range joins."""
from pathlib import Path
from struct import unpack_from

from get_remote_outcome import bgzf_text, get_range


def complete_prefix(blob):
    offset=0
    while offset+18<=len(blob):
        assert blob[offset:offset+4]==b'\x1f\x8b\x08\x04'
        assert blob[offset+12:offset+16]==b'BC\x02\x00'
        size=1+unpack_from('<H',blob,offset+16)[0]
        if offset+size>len(blob):break
        offset+=size
    return offset


def interval_gaps(spans,origins,folder):
    prev=spans[0][0]
    for lo,hi in spans:
        blob=get_range(origins,folder,lo,hi)
        stop=lo+complete_prefix(blob)
        if lo>prev:yield prev,lo
        prev=max(prev,stop)


def continuous_fragments(spans,origins,folder):
    prev=spans[0][0]
    for lo,hi in spans:
        blob=get_range(origins,folder,lo,hi)
        stop=lo+complete_prefix(blob)
        if lo>prev:
            gap=get_range(origins,folder,prev,lo)
            assert len(gap)==lo-prev==complete_prefix(gap)
            yield bgzf_text(gap)
            prev=lo
        if stop>prev:
            yield bgzf_text(blob[prev-lo:stop-lo])
            prev=stop


def lines_continuous(spans,origins,folder):
    carry=b''
    for i,part in enumerate(continuous_fragments(spans,origins,folder)):
        lines=(carry+part).split(b'\n')
        yield from lines[1 if i==0 else 0:-1]
        carry=lines[-1]
