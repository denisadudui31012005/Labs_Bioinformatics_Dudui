"""Lab 10: first-order DNA Markov models and likelihood ratios."""
import numpy as np

BASES = 'ATCG'
DEMO_A = 'ACGTATCGATTCGATATCATACACGTAT'
DEMO_B = 'ACGTAATCCTATCTTACTATTCTACTCAGTCC'
S1 = 'AGCTAAGATC'
S2 = 'CGCTACAACTGGTAC'
T = 'CATGCTAATCCGTACTGTAACAC'


class DNAModel:
    def __init__(self, sequence):
        self.sequence = ''.join(sequence.split()).upper()
        if not self.sequence or any(c not in BASES for c in self.sequence):
            raise ValueError('Expected nonempty DNA with A, T, C, G only.')
        indices = np.array([BASES.index(c) for c in self.sequence], dtype=int)
        self.base_counts = np.bincount(indices, minlength=4)
        # Encode each adjacent pair as an integer from 0 to 15.
        pair_codes = 4 * indices[:-1] + indices[1:]
        self.pair_counts = np.bincount(pair_codes, minlength=16).reshape(4, 4)

    def probabilities(self, alpha=0):
        if not np.isfinite(alpha) or alpha < 0:
            raise ValueError('Smoothing must be finite and nonnegative.')
        counts = self.pair_counts.astype(float) + alpha
        totals = counts.sum(axis=1, keepdims=True)
        return np.divide(counts, totals, out=np.zeros_like(counts), where=totals != 0)


def course_matrix(a, b):
    """The supplied reference lab's asymmetric adjustment, not a standard LLR."""
    p, q = a.probabilities(), b.probabilities()
    return np.where(p == q, 0, np.log2((p + .1) / (q + .4)))


def likelihood_matrix(a, b):
    """Standard conditional log-likelihood ratio with add-one smoothing."""
    return np.log2(a.probabilities(1) / b.probabilities(1))


def print_table(title, matrix, digits=4):
    print('\n' + title)
    print('     ' + ''.join(f'{base:>10}' for base in BASES))
    for base, row in zip(BASES, matrix):
        print(f'{base:>4} ' + ''.join(f'{v:10.{digits}f}' for v in row))


def report(model):
    print('\nSequence:', model.sequence)
    print('Nucleotide counts:', dict(zip(BASES, map(int, model.base_counts))))
    print('Transition-origin counts:', dict(zip(BASES, map(int, model.pair_counts.sum(axis=1)))))
    print_table('Dinucleotide counts', model.pair_counts, 0)
    print_table('Transition probability matrix', model.probabilities())


def compare(first, second, target=None):
    a, b = DNAModel(first), DNAModel(second)
    report(a)
    report(b)
    print_table('Reference lab logarithmic matrix', course_matrix(a, b))
    ratio = likelihood_matrix(a, b)
    print_table('Standard log2 likelihood ratio (add-one smoothing)', ratio)
    if target is not None:
        t = DNAModel(target)
        log_a = float(np.sum(t.pair_counts * np.log2(a.probabilities(1))))
        log_b = float(np.sum(t.pair_counts * np.log2(b.probabilities(1))))
        score = log_a - log_b
        print('\nTarget:', t.sequence)
        print(f'Conditional log likelihoods: {log_a:.4f}, {log_b:.4f} bits')
        print(f'Log-likelihood ratio: {score:.4f} bits')
        print('Equal likelihood' if np.isclose(score, 0, atol=1e-12) else
              f'Target transitions favor model {1 if score > 0 else 2}')


def main():
    print('LAB 10 — DEMONSTRATION')
    compare(DEMO_A, DEMO_B)
    print('\nLAB 10 — EXERCISE')
    compare(S1, S2, T)


if __name__ == '__main__':
    main()
