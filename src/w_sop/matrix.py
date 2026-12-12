from importlib import resources


def read_matching_matrix(file_path: str) -> tuple[list[list[int]], dict[str, int]]:
    codes_dict_to_inx: dict[str, int] = {}
    match_matrix: list[list[int]] = []
    with open(file_path) as infile:
        for l_inx, line in enumerate(infile):
            line = line.strip()
            is_first_col = True
            if l_inx == 0:
                for c in line.split(' '):
                    if c != '':
                        codes_dict_to_inx[c] = len(codes_dict_to_inx)
            else:
                match_matrix.append([])
                for c in line.split(' '):
                    if c != '':
                        if not is_first_col:
                            match_matrix[l_inx - 1].append(int(c))
                        is_first_col = False
    return match_matrix, codes_dict_to_inx


def translate_to_matrix_index(letter: str, code_to_index_dict: dict[str, int]) -> int:
    return code_to_index_dict[letter] if letter in code_to_index_dict else code_to_index_dict['*']


def load_matrix(matrix_file_name: str) -> tuple[list[list[int]], dict[str, int]]:
    """Reads a substitution matrix shipped in w_sop/data, e.g. 'BLOSUM62'."""
    matrix_file = resources.files('w_sop.data').joinpath(f'{matrix_file_name}.txt')
    with resources.as_file(matrix_file) as file_path:
        return read_matching_matrix(str(file_path))
