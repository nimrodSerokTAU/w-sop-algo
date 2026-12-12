from pathlib import Path


class MSA:
    dataset_name: str
    sequences: list[str]
    seq_names: list[str]
    weights: list[float]

    def __init__(self, dataset_name: str):
        self.dataset_name = dataset_name
        self.sequences = []
        self.seq_names = []
        self.weights = []

    def add_sequence_to_me(self, sequence: str, seq_name: str):
        self.sequences.append(sequence)
        self.seq_names.append(seq_name)

    def set_sequences_to_me(self, sequences: list[str], seq_names: list[str]):
        self.sequences = sequences.copy()
        self.seq_names = seq_names.copy()

    def read_me_from_fasta(self, file_path: Path):
        seq: str = ''
        seq_name: str = ''
        with open(file_path, 'r') as in_file:
            for line in in_file:
                line = line.strip()
                if len(line) == 0:
                    self.add_sequence_to_me(seq, seq_name)
                    return
                if line[0] == '>':
                    if len(seq) > 0:
                        self.add_sequence_to_me(seq, seq_name)
                        seq = ''
                    seq_name = line[1:]
                else:
                    seq += line
        if len(seq) > 0:
            self.add_sequence_to_me(seq, seq_name)

    def order_sequences(self, ordered_seq_names: list[str]):
        names_dict: dict[str, int] = {}
        for index, name in enumerate(self.seq_names):
            names_dict[name] = index
        ordered_seq: list[str] = []
        for seq_name in ordered_seq_names:
            current_index: int = names_dict[seq_name]
            ordered_seq.append(self.sequences[current_index])
        if len(ordered_seq) != len(self.sequences):
            print('we have rooted_longest_path_mid problem')  # TODO: throw error later
        else:
            self.sequences = ordered_seq
            self.seq_names = ordered_seq_names

    def get_msa_len(self) -> int:
        return len(self.sequences[0])

    def get_taxa_num(self) -> int:
        return len(self.sequences)

    def print_me_to_fasta_file(self, dir_path: Path):
        output_file_path = Path(f'{str(dir_path)}/{self.dataset_name}.fas')
        with (open(output_file_path, 'w') as outfile):
            for i, seq in enumerate(self.sequences):
                print(f'>{self.seq_names[i]}', file=outfile)
                print(seq, file=outfile)


def get_file_names_ordered(file_names: list[str]) -> tuple[str | None, list[str]]:
    true_file_name: str | None = None
    other_file_names: list[str] = []
    for file_name in file_names:
        if '_TRUE.' in file_name:
            true_file_name = file_name
        elif file_name.endswith('fasta') or file_name.endswith('afa') or file_name.endswith('fas'):
            other_file_names.append(file_name)
    return true_file_name, other_file_names
