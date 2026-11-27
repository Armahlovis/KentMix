
# ============================================================
# 20 NEWSGROUPS: MULTICLASS TEXT DATA PREPROCESSING
# Base R implementation
# ============================================================

# ------------------------------------------------------------
# 1. Download original dataset
# ------------------------------------------------------------

url <- paste0(
  "https://people.csail.mit.edu/jrennie/",
  "20Newsgroups/20news-bydate.tar.gz"
)

tmp_dir <- tempdir()

archive <- file.path(
  tmp_dir,
  "20news-bydate.tar.gz"
)

download.file(
  url,
  archive,
  mode = "wb",
  quiet = TRUE
)

extract_dir <- file.path(
  tmp_dir,
  "20news_data"
)

dir.create(
  extract_dir,
  showWarnings = FALSE
)

untar(
  archive,
  exdir = extract_dir
)

train_dir <- file.path(
  extract_dir,
  "20news-bydate-train"
)

test_dir <- file.path(
  extract_dir,
  "20news-bydate-test"
)

stopifnot(
  dir.exists(train_dir),
  dir.exists(test_dir)
)

# ------------------------------------------------------------
# 2. Read documents and extract category labels
# ------------------------------------------------------------

read_newsgroup <- function(root_dir, split_label) {

  class_dirs <- list.dirs(
    root_dir,
    recursive = FALSE,
    full.names = TRUE
  )

  result <- list()

  for (class_dir in class_dirs) {

    class_name <- basename(class_dir)

    files <- list.files(
      class_dir,
      full.names = TRUE,
      recursive = FALSE
    )

    for (file in files) {

      lines <- readLines(
        file,
        warn = FALSE,
        encoding = "UTF-8"
      )

      # Remove email/news headers
      separator <- which(lines == "")[1]

      if (!is.na(separator)) {
        lines <- lines[-seq_len(separator)]
      }

      result[[length(result) + 1L]] <- list(
        Class = class_name,
        Split = split_label,
        Message = paste(lines, collapse = " ")
      )
    }
  }

  result
}

train_docs <- read_newsgroup(
  train_dir,
  0L
)

test_docs <- read_newsgroup(
  test_dir,
  1L
)

documents <- c(
  train_docs,
  test_docs
)

raw_data <- data.frame(
  Class = vapply(
    documents,
    function(x) x$Class,
    character(1)
  ),

  Split = vapply(
    documents,
    function(x) x$Split,
    integer(1)
  ),

  Message = vapply(
    documents,
    function(x) x$Message,
    character(1)
  ),

  stringsAsFactors = FALSE
)

cat("Total documents:", nrow(raw_data), "\n")

# ------------------------------------------------------------
# 3. Numeric class encoding
# ------------------------------------------------------------

class_levels <- sort(unique(raw_data$Class))

raw_data$Class <- match(
  raw_data$Class,
  class_levels
) - 1L

class_mapping <- data.frame(
  Class = 0:(length(class_levels) - 1L),
  Category = class_levels
)

print(class_mapping)

# ------------------------------------------------------------
# 4. Tokenization
# ------------------------------------------------------------

stop_words <- c(
  "the", "and", "for", "you", "your",
  "are", "was", "were", "with", "this",
  "that", "have", "has", "had", "from",
  "will", "would", "can", "could", "not",
  "but", "all", "our", "out", "get",
  "got", "just", "its", "too", "what",
  "when", "who", "how", "why", "there",
  "they", "them", "their", "then", "than",
  "she", "her", "his", "him", "been",
  "being", "about", "into", "more", "some",
  "any", "now", "one", "two", "which",
  "also", "these", "those", "would", "could"
)


tokenize_text <- function(x) {

  # ----------------------------------------------------------
  # 1. Safely convert malformed text to valid UTF-8
  # ----------------------------------------------------------

  x <- iconv(
    x,
    from = "UTF-8",
    to = "UTF-8",
    sub = " "
  )

  # Fallback for any failed conversion
  if (is.na(x)) {
    x <- iconv(
      x,
      from = "latin1",
      to = "UTF-8",
      sub = " "
    )
  }

  if (is.na(x)) return(character(0))

  # ----------------------------------------------------------
  # 2. Normalize text
  # ----------------------------------------------------------

  x <- tolower(x)

  # Remove control characters
  x <- gsub(
    "[[:cntrl:]]",
    " ",
    x
  )

  # Remove URLs
  x <- gsub(
    "https?://[^[:space:]]+|www\\.[^[:space:]]+",
    " ",
    x
  )

  # Remove email addresses
  x <- gsub(
    "[[:alnum:]._%+-]+@[[:alnum:].-]+\\.[[:alpha:]]+",
    " ",
    x
  )

  # Retain alphabetic words
  x <- gsub(
    "[^a-z]+",
    " ",
    x
  )

  # ----------------------------------------------------------
  # 3. Extract tokens
  # ----------------------------------------------------------

  x <- trimws(x)

  if (!nzchar(x)) return(character(0))

  words <- strsplit(
    x,
    "\\s+"
  )[[1]]

  # ----------------------------------------------------------
  # 4. Remove stopwords and short tokens
  # ----------------------------------------------------------

  words <- words[
    nzchar(words) &
      nchar(words) >= 2 &
      !words %in% stop_words
  ]

  words
}


tokens_list <- lapply(
  raw_data$Message,
  tokenize_text
)

# ------------------------------------------------------------
# 5. Construct vocabulary
# ------------------------------------------------------------

document_frequency <- table(
  unlist(
    lapply(tokens_list, unique),
    use.names = FALSE
  )
)

# Minimum document frequency
min_df <- 10L

vocabulary_candidates <- names(
  document_frequency[
    document_frequency >= min_df
  ]
)

# Limit vocabulary to control memory requirements
max_features <- 2000L

vocabulary_candidates <- vocabulary_candidates[
  order(
    document_frequency[vocabulary_candidates],
    decreasing = TRUE
  )
]

vocabulary <- head(
  vocabulary_candidates,
  max_features
)

cat(
  "Selected vocabulary size:",
  length(vocabulary),
  "\n"
)

# ------------------------------------------------------------
# 6. Construct document-term frequency matrix
# ------------------------------------------------------------

n <- length(tokens_list)
p <- length(vocabulary)

X <- matrix(
  0L,
  nrow = n,
  ncol = p,
  dimnames = list(
    NULL,
    vocabulary
  )
)

for (i in seq_len(n)) {

  words <- tokens_list[[i]]

  words <- words[
    words %in% vocabulary
  ]

  if (length(words) > 0) {

    counts <- table(words)

    X[i, names(counts)] <- as.integer(counts)
  }
}

# ------------------------------------------------------------
# 7. Assemble numeric dataset
# ------------------------------------------------------------

feature_cols <- vocabulary

newsgroups_numeric <- data.frame(
  Class = as.integer(raw_data$Class),
  Split = as.integer(raw_data$Split),
  X,
  check.names = FALSE
)

# ------------------------------------------------------------
# 8. Validation
# ------------------------------------------------------------

cat("\n20 NEWSGROUPS SUMMARY\n")

cat(
  "Observations:",
  nrow(newsgroups_numeric),
  "\n"
)

cat(
  "Features:",
  length(feature_cols),
  "\n"
)

cat(
  "Classes:",
  length(unique(newsgroups_numeric$Class)),
  "\n"
)

cat("\nClass frequencies:\n")

print(
  table(newsgroups_numeric$Class)
)

cat("\nTrain/test frequencies:\n")

print(
  table(newsgroups_numeric$Split)
)

# All columns numeric
stopifnot(
  all(vapply(
    newsgroups_numeric,
    is.numeric,
    logical(1)
  ))
)

# Nonnegative integer word counts
stopifnot(
  all(
    as.matrix(
      newsgroups_numeric[, feature_cols]
    ) >= 0
  )
)

stopifnot(
  all(
    as.matrix(
      newsgroups_numeric[, feature_cols]
    ) ==
      floor(
        as.matrix(
          newsgroups_numeric[, feature_cols]
        )
      )
  )
)

stopifnot(
  all(newsgroups_numeric$Class %in% 0:19),
  all(newsgroups_numeric$Split %in% 0:1)
)

# ------------------------------------------------------------
# 9. Inspect
# ------------------------------------------------------------

print(
  newsgroups_numeric[1:6, 1:12],
  row.names = FALSE
)

str(
  newsgroups_numeric[, 1:12]
)

# ------------------------------------------------------------
# 10. Dataset specification
# ------------------------------------------------------------

datasets <- list(

  Newsgroups = list(
    data = newsgroups_numeric,
    class_col = "Class",
    feature_cols = feature_cols
  )

)
