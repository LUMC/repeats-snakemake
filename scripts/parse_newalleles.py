from re import search

def describe(seq: str, motifs: list[str]) -> str:
    if not seq:
        return ''
    for motif in motifs:
        if match := search(f'({motif})+', seq):
            start, end = match.span()
            length = (end - start) // len(motif)
            return (
                describe(seq[:start], motifs) + f'{motif}({length})' +
                describe(seq[end:], motifs))
    return f'{seq}(1)'
