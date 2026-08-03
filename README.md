# UPRG: Universal Proximity Range Graph

UPRG is a graph-based index for range-filtering approximate nearest-neighbor
search (RFANNS) in high-dimensional vector datasets.

The current implementation supports one numeric filter attribute. Data vectors
must be sorted in ascending attribute order; each vector's row position is its
filterable ID.

## Build

Requirements:

- Linux on x86-64
- A C++17 compiler
- CMake 3.16 or newer

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The build produces:

- `build/buildindex`: construct a UPRG index
- `build/search`: evaluate a list of search `ef` values
- `build/group_recall`: report detailed metrics for one configuration

Use `--help` to display the current options for any executable.

## Vector format

Data and query files use the following native-endian binary layout:

```text
int32 vector_count
int32 dimension
float32 vectors[vector_count][dimension]
```

Data vectors must be sorted by the filter attribute. Query vectors do not need
attribute sorting.

## Construct an index

```bash
./build/buildindex \
  --data_path /path/to/data.bin \
  --index_file /path/to/index.bin \
  --M 32 \
  --M_min 8 \
  --alpha 0.1 \
  --ef_construction 100 \
  --threads 1
```

Required options:

| Option | Meaning |
| --- | --- |
| `--data_path` | Attribute-sorted input vectors |
| `--index_file` | Output index path |
| `--M` | Maximum graph degree |
| `--ef_construction` | Construction candidate-list size |
| `--threads` | Number of construction workers |

Optional options:

| Option | Default | Meaning |
| --- | ---: | --- |
| `--M_min` | `8` | Minimum dynamic graph degree |
| `--alpha` | `0.1` | Layer-dependent degree reduction coefficient |
| `--ways` | `2` | Segment-tree fanout |

## Range and ground-truth files

If the range prefix is `/path/to/range/range`, suffix `9` reads
`/path/to/range/range9.bin`. Each range file stores one inclusive `int32`
`(left, right)` pair per query.

The matching ground-truth file stores ten `int32` nearest-neighbor IDs per
query. It uses the same suffix convention.

## Search an index

```bash
./build/search \
  --data_path /path/to/data.bin \
  --query_path /path/to/query.bin \
  --range_saveprefix /path/to/range/range \
  --groundtruth_saveprefix /path/to/groundtruth/gt \
  --index_file /path/to/index.bin \
  --result_saveprefix /path/to/results/uprg_ \
  --M 32 \
  --M_min 8 \
  --alpha 0.1
```

Required options:

| Option | Meaning |
| --- | --- |
| `--data_path` | Data vectors used to construct the index |
| `--query_path` | Query vectors |
| `--range_saveprefix` | Range-file prefix |
| `--groundtruth_saveprefix` | Ground-truth-file prefix |
| `--index_file` | Input UPRG index |
| `--result_saveprefix` | Output CSV prefix |
| `--M` | Base query degree, normally matching index construction |

Optional options:

| Option | Default | Meaning |
| --- | ---: | --- |
| `--M_min` | `8` | Minimum dynamic query degree |
| `--alpha` | `0.1` | Dynamic query degree coefficient |
| `--suffixes` | `0..9,17` | Comma-separated range suffixes |
| `--ef_list` | Built-in sweep | Comma-separated search `ef` values |
| `--strict_edge_budget` | Disabled | Count every inspected in-range edge against the budget |
| `--generate_groundtruth` | Disabled | Generate exact top-10 ground truth before search |

When `--suffixes` is omitted, search reads range and ground-truth files for
suffixes `0` through `9`, followed by suffix `17`. All corresponding files must
exist. To query only selected files, use for example:

```bash
--suffixes 5,8,9,17
```

The output file for suffix `9` is `<result_saveprefix>9.csv`. Each row contains:

```text
ef,recall,qps,average_distance_computations,average_hops
```

## Datasets used in experiments

| Dataset | Vector type | Dimension | Filter attribute |
| --- | --- | ---: | --- |
| [DEEP](https://research.yandex.com/blog/benchmarks-for-billion-scale-similarity-search) | Image | 96 | Synthetic uniform |
| [GloVe](https://nlp.stanford.edu/projects/glove/) | Text | 200 | Synthetic uniform |
| [RedCaps](https://redcaps.xyz/) | Multimodal | 512 | Timestamp |
| [WIT](https://github.com/google-research-datasets/wit) | Image | 2,048 | Image size |
| [YouTube-8M](https://research.google.com/youtube8m/download.html) | Audio / video | 128 / 1,024 | Publish time / comments |
| [LAION](https://laion.ai/blog/laion-400-open-dataset/) | Image | 512 | Synthetic uniform |
