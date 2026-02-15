# UPRG: Universal Proximity Range Graph

Space-efficient graph-based index for Range-Filtering Approximate Nearest Neighbor Search (RFANNS) in high-dimensional spaces.

## Quick Start

### Build

```bash
mkdir build && cd build && cmake .. && make
```

### Construct Index

#### Parameters:

**`--data_path`**: The input data over which to build an index, in .bin format. The first 4 bytes represent number of points as integer. The next 4 bytes represent the dimension of data as integer. The following `n*d*sizeof(float)` bytes contain the contents of the data one data point at a time. The data points should be already sorted in ascending order by the attribute.

**`--index_file`**: The constructed index will be saved to this file, in .bin format.

**`--M`**: The degree of the graph index.

**`--M_min`**: Minimum degree constraint for all layers (default: 8).

**`--alpha`**: Dynamic M reduction coefficient for different layers (default: 0.1).

**`--ef_construction`**: The size of result set during index building.

**`--threads`**: The number of threads for index building.

**`--ways`**: Split factor for the segment tree (number of child segments per node). Must be `>= 2`.

#### Command:
```bash
./tests/buildindex --data_path [path to data points] \
                   --index_file [file path to save index] \
                   --M [integer] \
                   --ef_construction [integer] \
                   --threads [integer] \
                   --alpha [float] \
                   --M_min [integer] \
                   --ways [integer]
```

#### Example:
```bash
./tests/buildindex --data_path data.bin \
                   --index_file index.bin \
                   --M 32 \
                   --ef_construction 400 \
                   --threads 16 \
                   --alpha 0.1 \
                   --M_min 8 \
                   --ways 2
```

### Search

#### Parameters:

**`--data_path`**: The data points over which the index is built, in .bin format. The first 4 bytes represent number of points as integer. The next 4 bytes represent the dimension of data as integer. The following `n*d*sizeof(float)` bytes contain the contents of the data one data point at a time. The data points should be already sorted in ascending order by the attribute.

**`--query_path`**: The query vectors, in .bin format. The first 4 bytes represent number of points as integer. The next 4 bytes represent the dimension of data as integer. The following `n*d*sizeof(float)` bytes contain the contents of the query one query point at a time.

**`--range_saveprefix`**: The path of folder where query range files will be saved.

**`--groundtruth_saveprefix`**: The path of folder where groundtruth files will be saved.

**`--index_file`**: The file path where the constructed index is saved, in .bin format.

**`--result_saveprefix`**: The path of folder where result files will be saved.

**`--M`**: The degree of the graph index. It should equal the 'M' used for constructing index.

**`--M_min`**: Minimum dynamic M value for query processing (default: 8).

**`--alpha`**: Dynamic M reduction coefficient for query processing (default: 0.10).

#### Command:
```bash
./tests/search --data_path [path to data points] \
               --query_path [path to query points] \
               --range_saveprefix [folder path to save query ranges] \
               --groundtruth_saveprefix [folder path to save groundtruth] \
               --index_file [path of the index file] \
               --result_saveprefix [folder path to save results] \
               --M [integer] \
               --M_min [integer] \
               --alpha [float]
```

#### Example:
```bash
./tests/search --data_path data.bin \
               --query_path query.bin \
               --range_saveprefix range \
               --groundtruth_saveprefix gt \
               --index_file index.bin \
               --result_saveprefix result \
               --M 32 \
               --M_min 8 \
               --alpha 0.10
```

## Datasets

| Dataset | Vector Type | Dimensions | Attribute Type |
|---------|-------------|------------|----------------|
| [DEEP](https://research.yandex.com/blog/benchmarks-for-billion-scale-similarity-search)  | Image | 96 | uniform random |
| [Glove](https://nlp.stanford.edu/projects/glove/) | Text | 200 | uniform random |
| [Redcaps](https://redcaps.xyz/) | Multi-modality | 512 | timestamp |
| [WIT-Image](https://github.com/google-research-datasets/wit) | Image | 2,048 | image size |
| [YouTube-Audio](https://research.google.com/youtube8m/download.html) | Audio | 128 | publish time |
| [YouTube-RGB](https://research.google.com/youtube8m/download.html) | Video | 1,024 | # of comments |
| [LAION](https://laion.ai/blog/laion-400-open-dataset/) | Image | 512 | uniform random |
