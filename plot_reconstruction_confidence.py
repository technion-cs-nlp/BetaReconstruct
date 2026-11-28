"""
Reconstruct an ancestral sequence with BetaReconstruct and plot the confidence of each residue.

BetaReconstruct generates the ancestral sequence token by token. At each step, the model assigns a
probability to every token (softmax), and the token with the highest probability is generated.
These probabilities are obtained during inference at no additional cost and serve as a
position-specific measure of confidence: residues with a low probability are more likely to be
reconstructed incorrectly.

This script runs one reconstruction, in the same way as align_infer_or_reconstruct.py --reconstruct,
records the probability of each generated token, and writes two files:
    <output>            a plot of the reconstructed sequence, in which the background of each residue
                        is colored by the probability of the token that contains it (a token can
                        encode several amino acids, which then share the same probability)
    <output stem>.csv   one row per reconstructed residue: its position, the residue, its
                        probability, and the token it belongs to

If the true ancestral sequence is known (e.g., for simulated data), the plot shows the reconstructed
sequence aligned to the true one, and marks mismatches, false ancestral insertions (reconstructed
residues that are not in the true ancestor) and false ancestral deletions (true residues that are
missing from the reconstruction).

Input, as in align_infer_or_reconstruct.py:
    FASTA file   With --outgroup, the named sequences form the outgroup and the ancestor of all other
                 sequences (the ingroup) is reconstructed. Without --outgroup, the root of all
                 sequences is reconstructed.
    CSV file     One row (--row, counted from 0) is reconstructed, using its seq_x column, or its
                 outgroup and ingroup columns, or its unaligned_seqs column. If the file has a `true`
                 column, it is used as the true ancestral sequence.

Examples:
    # Reconstruct an internal node and plot the confidence
    python plot_reconstruction_confidence.py \
        --model_path dotan1111/BetaReconstruct_Configuration1_internal_nodes \
        --input example_inputs_for_align_infer_or_reconstruct/internal_node_example.fasta \
        --outgroup example_inputs_for_align_infer_or_reconstruct/internal_node_outgroup.txt \
        --output outputs/internal_node_example_confidence.png

    # The same, compared with the known ancestral sequence
    python plot_reconstruction_confidence.py \
        --model_path dotan1111/BetaReconstruct_Configuration1_internal_nodes \
        --input example_inputs_for_align_infer_or_reconstruct/internal_node_example.fasta \
        --outgroup example_inputs_for_align_infer_or_reconstruct/internal_node_outgroup.txt \
        --true_ancestor example_inputs_for_align_infer_or_reconstruct/internal_node_example_true_ancestor.fasta \
        --output outputs/internal_node_example_confidence_vs_true.png

    # One instance (row 3) of a test set; the `true` column is used automatically
    python plot_reconstruction_confidence.py \
        --model_path dotan1111/BetaReconstruct_Configuration1_internal_nodes \
        --input data/DI3_internal_nodes_test.csv --row 3 \
        --output outputs/DI3_instance_3_confidence.png

Requires matplotlib, in addition to the packages in requirements.txt.
"""
import argparse
import math
import os

import matplotlib
matplotlib.use("Agg")  # write files without a display
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

try:
    from align_infer_or_reconstruct import (SPECIAL_TOKENS, fasta_iter, load_model_and_tokenizer,  # noqa: E402
                                            prepare_csv_row_input, prepare_fasta_input, read_outgroup_names)
except ModuleNotFoundError as error:
    if error.name != "align_infer_or_reconstruct":
        raise
    raise SystemExit("Error: plot_reconstruction_confidence.py must be in the same folder as "
                     "align_infer_or_reconstruct.py (the BetaReconstruct repository folder).")

TASK = "reconstruct"
TASK_TOKEN = SPECIAL_TOKENS[TASK]

# Two-color scale of the plot: low probability = red, high probability = pale blue
LOW_COLOR, HIGH_COLOR = "#C8423B", "#DCEAF5"
COLOR_MAP = LinearSegmentedColormap.from_list("confidence", [LOW_COLOR, HIGH_COLOR])
COLOR_NORM = Normalize(vmin=0, vmax=1)
GAP_COLOR = "#BDBDBD"
SEQUENCE_FONT = "DejaVu Sans Mono"


def parse_arguments():
    parser = argparse.ArgumentParser(description="Reconstruct an ancestral sequence with BetaReconstruct and plot "
                                                 "the confidence (token probability) of each residue.")
    parser.add_argument("--model_path", type=str, required=True, help="Path or name of the trained model")
    parser.add_argument("--input", type=str, required=True, help="Input FASTA file, or CSV file (see --row)")
    parser.add_argument("--output", type=str, required=True,
                        help="Output image (.png; .pdf and .svg also work). The per-residue probabilities are "
                             "written next to it, with the same name and a .csv extension.")
    parser.add_argument("--outgroup", type=str, default=None,
                        help="FASTA input: the names of the outgroup sequences, comma-separated or as a .txt file "
                             "with one name per line. All other sequences form the ingroup, and the ancestor of "
                             "the ingroup is reconstructed.")
    parser.add_argument("--row", type=int, default=0, help="CSV input: the row to reconstruct, counted from 0 (default: 0)")
    parser.add_argument("--true_ancestor", type=str, default=None,
                        help="Optional FASTA file with the true ancestral sequence. The plot then shows the "
                             "reconstruction aligned to it. For CSV input, the `true` column is used if this is not given.")
    parser.add_argument("--width", type=int, default=60, help="Number of residues per line in the plot (default: 60)")
    parser.add_argument("--title", type=str, default=None, help="Optional title of the plot")
    return parser.parse_args()


def read_single_sequence(path):
    """The first sequence of a FASTA file (gap characters are removed)."""
    records = list(fasta_iter(path))
    if not records:
        raise ValueError(f"Error: No sequence found in {path}")
    if len(records) > 1:
        print(f"Warning: {path} contains {len(records)} sequences; using the first one ({records[0][0]}).")
    return records[0][1]


def prepare_input(args):
    """
    Build the input string of the model, as align_infer_or_reconstruct.py does.
    Returns (input string, true ancestral sequence or None).
    """
    true_sequence = read_single_sequence(args.true_ancestor) if args.true_ancestor else None
    if args.input.endswith(".csv"):
        if args.outgroup is not None:
            print("Warning: --outgroup is ignored for CSV input; use the seq_x column or the outgroup and ingroup columns.")
        df = pd.read_csv(args.input)
        internal_node_columns = "seq_x" in df.columns or ("outgroup" in df.columns and "ingroup" in df.columns)
        if "unaligned_seqs" not in df.columns and not internal_node_columns:
            raise ValueError("CSV must contain a column named 'unaligned_seqs' (or, to reconstruct internal nodes, "
                             "'seq_x' or 'outgroup' and 'ingroup').")
        if not 0 <= args.row < len(df):
            raise ValueError(f"Error: --row {args.row} is out of range; {args.input} has rows 0 to {len(df) - 1}.")
        row = df.iloc[args.row]
        input_string = prepare_csv_row_input(row, df.columns, TASK)
        if true_sequence is None and "true" in df.columns and isinstance(row["true"], str):
            true_sequence = row["true"].replace("-", "")
    elif args.input.endswith((".fasta", ".fa")):
        outgroup_names = read_outgroup_names(args.outgroup) if args.outgroup is not None else None
        input_string = prepare_fasta_input(args.input, TASK, outgroup_names)
    else:
        raise ValueError("Unsupported input type. Use a .fasta file or a .csv file.")
    return input_string, true_sequence


def generate_with_probabilities(model, tokenizer, input_string):
    """
    Greedy generation, as in align_infer_or_reconstruct.generate_output, that also returns the
    probability the model assigned to each token it generated.
    Returns (ids of the generated tokens, without the input; the probability of each of them).
    """
    inputs = tokenizer(input_string, return_tensors="pt").to(model.device)
    input_len = inputs["input_ids"].shape[1]
    max_length = model.config.max_position_embeddings
    # greedy decoding; output_logits returns the model's logits at each generation step
    options = dict(do_sample=False, num_beams=1, return_dict_in_generate=True, output_logits=True)

    with torch.no_grad():
        try:
            outputs = model.generate(**inputs, max_length=max_length, **options)
        except Exception:
            try:
                outputs = model.generate(**inputs, max_new_tokens=max_length, **options)
                print(f"Warning: Input too long ({input_len} tokens). Falling back to `max_new_tokens={max_length}`.")
            except Exception as e:
                raise RuntimeError(f"Model generation failed: {e}")

    token_ids = outputs.sequences[0, input_len:].tolist()
    probabilities = [torch.softmax(step_logits[0].float(), dim=-1)[token_id].item()
                     for step_logits, token_id in zip(outputs.logits, token_ids)]
    return token_ids, probabilities


def tokens_to_residues(tokenizer, token_ids, probabilities):
    """
    Split the generated tokens into residues; each residue gets the probability of its token.
    The prediction is cleaned up as in align_infer_or_reconstruct.generate_output: it ends at the
    end-of-sequence token, and the whitespace added by the tokenizer is removed.
    Returns one dict per residue: residue, probability, token_index (counted from 1), token.
    """
    eos_text = "".join(tokenizer.decode([tokenizer.eos_token_id]).split())
    residues = []
    for token_index, (token_id, probability) in enumerate(zip(token_ids, probabilities), start=1):
        if token_id == tokenizer.eos_token_id:
            break
        token = "".join(tokenizer.decode([token_id], skip_special_tokens=False).split())
        if token in (eos_text, TASK_TOKEN):
            break
        token = token.replace("!", ";").replace("*", "-")
        for residue in token:
            residues.append({"residue": residue, "probability": probability, "token_index": token_index, "token": token})
    return residues


def decode_prediction(tokenizer, token_ids):
    """The prediction as align_infer_or_reconstruct.generate_output decodes it; used as a consistency check."""
    prediction = "".join(tokenizer.decode(token_ids, skip_special_tokens=False).split())
    prediction = prediction.split(TASK_TOKEN)[0]
    eos_text = tokenizer.decode([tokenizer.eos_token_id])
    if eos_text in prediction:
        prediction = prediction.split(eos_text)[0]
    return prediction.replace("!", ";").replace("*", "-")


def align_to_true(predicted, true):
    """
    Global pairwise alignment of the predicted and the true sequence with unit costs for mismatches,
    insertions and deletions (the alignment behind the Levenshtein distance; on ties, a
    match/mismatch is preferred over a gap).
    Returns the alignment columns as tuples (true residue, predicted residue, index of the predicted
    residue, kind), with '-' for a gap, index None when the predicted residue is missing, and kind one
    of correct / mismatch / false_insertion / false_deletion.
    """
    n, m = len(predicted), len(true)
    # distance[i, j] = edit distance between predicted[:i] and true[:j]
    distance = np.zeros((n + 1, m + 1), dtype=np.int64)
    distance[:, 0] = np.arange(n + 1)
    distance[0, :] = np.arange(m + 1)
    true_codes = np.array([ord(residue) for residue in true], dtype=np.int64)
    for i in range(1, n + 1):
        # best of (match/mismatch, false insertion of predicted[i-1]) for all j at once
        row = np.minimum(distance[i - 1, :-1] + (true_codes != ord(predicted[i - 1])), distance[i - 1, 1:] + 1)
        # then, left to right, the false deletion of true[j-1]
        previous = distance[i, 0]
        for j in range(1, m + 1):
            value = min(row[j - 1], previous + 1)
            distance[i, j] = value
            previous = value

    # traceback from the end of both sequences
    columns = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and distance[i, j] == distance[i - 1, j - 1] + (predicted[i - 1] != true[j - 1]):
            kind = "correct" if predicted[i - 1] == true[j - 1] else "mismatch"
            columns.append((true[j - 1], predicted[i - 1], i - 1, kind))
            i, j = i - 1, j - 1
        elif i > 0 and distance[i, j] == distance[i - 1, j] + 1:
            columns.append(("-", predicted[i - 1], i - 1, "false_insertion"))
            i -= 1
        else:
            columns.append((true[j - 1], "-", None, "false_deletion"))
            j -= 1
    return columns[::-1]


def text_color(rgba):
    """Black text on light backgrounds, white text on dark ones."""
    red, green, blue = rgba[:3]
    return "white" if 0.299 * red + 0.587 * green + 0.114 * blue < 0.5 else "black"


def plot_confidence(residues, output, columns=None, width=60, title=None):
    """
    Plot the predicted sequence with the background of each residue colored by its probability.
    residues: the output of tokens_to_residues.
    columns: the output of align_to_true; if given, the true sequence is shown above the predicted
    one, with a marker line between them ('|' match, 'x' mismatch).
    """
    with_true = columns is not None
    if not with_true:
        columns = [(None, r["residue"], index, "predicted") for index, r in enumerate(residues)]
    probabilities = [r["probability"] for r in residues]
    kinds = [kind for *_, kind in columns]
    width = max(1, min(width, len(columns)))    # residues per line
    n_blocks = math.ceil(len(columns) / width)
    figure_columns = max(width, 30)             # the figure is at least 30 residues wide, for the color bar and legend

    # layout, in units of one residue cell
    cell_w, cell_h = 0.17, 0.26                 # inches per alignment column / per row
    label_w = 1.45                              # inches on the left for the row labels and positions
    rows_in_block = 3 if with_true else 1       # True, markers, Predicted / Predicted
    block_rows = rows_in_block + 0.6            # a block and the space below it
    top, bottom = (0.5 if title else 0.15), 0.95  # inches for the title and for the color bar
    y_min, y_max = -0.6, (n_blocks - 1) * block_rows + rows_in_block - 0.4
    blocks_h = (y_max - y_min) * cell_h
    fig_w = label_w + figure_columns * cell_w + 0.3
    fig_h = top + blocks_h + bottom
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([0, bottom / fig_h, 1, blocks_h / fig_h])
    ax.set_xlim(-label_w / cell_w, figure_columns + 0.3 / cell_w)
    ax.set_ylim(y_max, y_min)
    ax.axis("off")
    x_label = -label_w / cell_w + 0.15 / cell_w   # left edge of the row labels
    x_number = -0.9                               # right edge of the position numbers
    font_size = 8.5

    true_position = predicted_position = 0  # residues drawn so far
    for block in range(n_blocks):
        y_true = block * block_rows
        y_marker, y_predicted = (y_true + 1, y_true + 2) if with_true else (None, y_true)
        # row labels and the position of the first residue of each row
        row_labels = [(y_predicted, "Predicted", predicted_position)]
        if with_true:
            row_labels.append((y_true, "True", true_position))
        for y, label, position in row_labels:
            ax.text(x_label, y, label, ha="left", va="center", fontsize=font_size)
            ax.text(x_number, y, str(position + 1), ha="right", va="center", fontsize=font_size - 1,
                    family=SEQUENCE_FONT, color="#757575")
        for x, (true_residue, predicted_residue, index, kind) in enumerate(columns[block * width:(block + 1) * width]):
            if with_true:
                ax.text(x, y_true, true_residue, ha="center", va="center", fontsize=font_size, family=SEQUENCE_FONT,
                        color="#9E9E9E" if true_residue == "-" else "black")
                marker = {"correct": "|", "mismatch": "×"}.get(kind, "")
                ax.text(x, y_marker, marker, ha="center", va="center", fontsize=font_size, family=SEQUENCE_FONT,
                        color=LOW_COLOR if kind == "mismatch" else "#757575",
                        fontweight="bold" if kind == "mismatch" else "normal")
                true_position += true_residue != "-"
            # predicted residue: background = probability; grey where a true residue is missing
            face = GAP_COLOR if index is None else COLOR_MAP(COLOR_NORM(probabilities[index]))
            ax.add_patch(Rectangle((x - 0.5, y_predicted - 0.5), 1, 1, facecolor=face, edgecolor="white", linewidth=0.6))
            ax.text(x, y_predicted, predicted_residue, ha="center", va="center", fontsize=font_size,
                    family=SEQUENCE_FONT, color="#616161" if index is None else text_color(face),
                    fontweight="bold" if kind in ("mismatch", "false_insertion") else "normal")
            predicted_position += index is not None

    # color bar, with its label above it
    color_bar_axes = fig.add_axes([label_w / fig_w, 0.32 / fig_h, min(3.0, figure_columns * cell_w * 0.45) / fig_w, 0.12 / fig_h])
    color_bar = fig.colorbar(plt.cm.ScalarMappable(norm=COLOR_NORM, cmap=COLOR_MAP), cax=color_bar_axes,
                             orientation="horizontal")
    color_bar.set_label("Model probability", fontsize=font_size)
    color_bar.ax.xaxis.set_label_position("top")
    color_bar.ax.tick_params(labelsize=font_size - 1, length=2)
    color_bar.outline.set_visible(False)

    # legend of the error marks, only for the marks that appear in the plot
    handles = []
    if "false_deletion" in kinds:
        handles.append(Patch(facecolor=GAP_COLOR, label="False deletion (gap)"))
    if "mismatch" in kinds or "false_insertion" in kinds:
        handles.append(Patch(facecolor="none", edgecolor="none", label="×  mismatch,  bold = error"))
    if handles:
        fig.legend(handles=handles, loc="lower right", bbox_to_anchor=(1 - 0.3 / fig_w, 0.2 / fig_h),
                   frameon=False, fontsize=font_size, handlelength=1.2)
    if title:
        fig.text(label_w / fig_w, 1 - 0.25 / fig_h, title, fontsize=font_size + 1, ha="left", va="center")

    fig.savefig(output, dpi=300)
    plt.close(fig)


def write_probabilities(path, residues, columns=None):
    """One row per predicted residue; with the true sequence, also how the residue compares with it."""
    table = pd.DataFrame(residues, columns=["residue", "probability", "token_index", "token"])
    table.insert(0, "position", range(1, len(table) + 1))
    table["probability"] = table["probability"].round(6)
    if columns is not None:
        table["compared_to_true"] = [kind for _, _, index, kind in columns if index is not None]
    table.to_csv(path, index=False)


def main(args):
    print(args)
    if not os.path.exists(args.input):
        raise FileNotFoundError(f"Input path does not exist: {args.input}")
    if args.true_ancestor is not None and not os.path.isfile(args.true_ancestor):
        raise FileNotFoundError(f"True ancestor file does not exist: {args.true_ancestor}")
    probabilities_path = os.path.splitext(args.output)[0] + ".csv"
    if os.path.abspath(probabilities_path) in (os.path.abspath(args.input), os.path.abspath(args.output)):
        raise ValueError(f"Error: --output must be an image file (e.g., .png) whose .csv twin ({probabilities_path}) "
                         "is not the input file.")

    input_string, true_sequence = prepare_input(args)
    model, tokenizer = load_model_and_tokenizer(args.model_path)
    token_ids, probabilities = generate_with_probabilities(model, tokenizer, input_string)
    residues = tokens_to_residues(tokenizer, token_ids, probabilities)
    prediction = "".join(r["residue"] for r in residues)
    if not prediction:
        raise RuntimeError("The model generated an empty sequence.")
    if prediction != decode_prediction(tokenizer, token_ids):
        print("Warning: the per-token decoding differs from the decoding of align_infer_or_reconstruct.py; "
              "check the reconstructed sequence.")
    print(f"Result: {prediction}")
    print(f"Mean probability: {np.mean([r['probability'] for r in residues]):.3f}; "
          f"lowest: {min(r['probability'] for r in residues):.3f}")

    columns = None
    if true_sequence:
        columns = align_to_true(prediction, true_sequence)
        counts = {kind: sum(k == kind for *_, k in columns)
                  for kind in ("correct", "mismatch", "false_insertion", "false_deletion")}
        print(f"Compared with the true ancestor ({len(true_sequence)} residues): {counts['correct']} correct, "
              f"{counts['mismatch']} mismatches, {counts['false_insertion']} false insertions, "
              f"{counts['false_deletion']} false deletions")

    output_folder = os.path.dirname(args.output)
    if output_folder:
        os.makedirs(output_folder, exist_ok=True)
    plot_confidence(residues, args.output, columns, args.width, args.title)
    print(f"Saved plot to: {args.output}")
    write_probabilities(probabilities_path, residues, columns)
    print(f"Saved per-residue probabilities to: {probabilities_path}")


if __name__ == "__main__":
    main(parse_arguments())
