
# ============================================================
# SMS SPAM COLLECTION: TEXT DATA PREPROCESSING
# Base R implementation
# ============================================================

# ------------------------------------------------------------
# 1. Download dataset
# ------------------------------------------------------------

url <- paste0(
  "https://archive.ics.uci.edu/",
  "static/public/228/sms+spam+collection.zip"
)

tmp_dir <- tempdir()
zip_file <- file.path(tmp_dir, "sms_spam.zip")

download.file(
  url,
  zip_file,
  mode = "wb",
  quiet = TRUE
)

unzip(zip_file, exdir = tmp_dir)

sms_file <- list.files(
  tmp_dir,
  pattern = "^SMSSpamCollection$",
  recursive = TRUE,
  full.names = TRUE
)[1]

stopifnot(!is.na(sms_file))

# ------------------------------------------------------------
# 2. Read raw messages
# ------------------------------------------------------------

lines <- readLines(
  sms_file,
  encoding = "UTF-8",
  warn = FALSE
)

tab_pos <- regexpr("\t", lines, fixed = TRUE)

sms <- data.frame(
  Class = substr(lines, 1, tab_pos - 1),
  Message = substr(lines, tab_pos + 1, nchar(lines)),
  stringsAsFactors = FALSE
)

sms$Class <- factor(
  sms$Class,
  levels = c("ham", "spam")
)

sms <- sms[
  !is.na(sms$Class) &
    nzchar(sms$Message),
]

# ------------------------------------------------------------
# 3. Tokenization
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
  "any", "now", "one", "two"
)

tokenize_text <- function(x) {

  x <- tolower(x)

  # Remove URLs and email addresses
  x <- gsub(
    "https?://[^ ]+|www\\.[^ ]+",
    " ",
    x
  )

  x <- gsub(
    "[[:alnum:]._%+-]+@[[:alnum:].-]+\\.[[:alpha:]]+",
    " ",
    x
  )

  # Retain alphabetic tokens
  x <- gsub("[^a-z]+", " ", x)

  words <- strsplit(trimws(x), "\\s+")[[1]]

  words <- words[
    nzchar(words) &
      nchar(words) >= 2 &
      !words %in% stop_words
  ]

  words
}

tokens_list <- lapply(
  sms$Message,
  tokenize_text
)

# ------------------------------------------------------------
# 4. Construct vocabulary
# ------------------------------------------------------------

document_frequency <- table(
  unlist(
    lapply(tokens_list, unique),
    use.names = FALSE
  )
)

vocabulary <- names(
  document_frequency[
    document_frequency >= 5 &
      document_frequency <= 0.80 * nrow(sms)
  ]
)

# Remove empty documents if necessary
valid <- lengths(tokens_list) > 0

sms <- sms[valid, , drop = FALSE]
tokens_list <- tokens_list[valid]

# ------------------------------------------------------------
# 5. Construct document-term count matrix
# ------------------------------------------------------------

p <- length(vocabulary)
n <- length(tokens_list)

X <- matrix(
  0L,
  nrow = n,
  ncol = p,
  dimnames = list(NULL, vocabulary)
)

for (i in seq_len(n)) {

  words <- tokens_list[[i]]

  words <- words[words %in% vocabulary]

  if (length(words) > 0) {

    word_counts <- table(words)

    X[i, names(word_counts)] <- as.integer(word_counts)

  }
}

# ------------------------------------------------------------
# 6. Assemble final dataset
# ------------------------------------------------------------

sms_data <- data.frame(
  Class = droplevels(sms$Class),
  X,
  check.names = FALSE
)


# ------------------------------------------------------------
# Convert SMS dataset entirely to numeric
# ------------------------------------------------------------

sms_numeric <- sms_data

# Encode response
sms_numeric$Class <- ifelse(
  sms_numeric$Class == "ham",
  0L,
  1L
)

# Ensure all predictors are integer counts
feature_cols <- setdiff(
  names(sms_numeric),
  "Class"
)

sms_numeric[feature_cols] <- lapply(
  sms_numeric[feature_cols],
  as.integer
)

# Ensure response is numeric
sms_numeric$Class <- as.integer(
  sms_numeric$Class
)

# ------------------------------------------------------------
# Validation
# ------------------------------------------------------------

stopifnot(
  all(vapply(sms_numeric, is.numeric, logical(1)))
)

stopifnot(
  all(as.matrix(sms_numeric[, feature_cols]) >= 0)
)

stopifnot(
  all(sms_numeric$Class %in% c(0L, 1L))
)

head(sms_numeric[, 1:10])

str(sms_numeric)

feature_cols <- vocabulary

# ------------------------------------------------------------
# 7. Validation
# ------------------------------------------------------------

cat("\nSMS DATASET SUMMARY\n")

cat("Documents:", nrow(sms_data), "\n")
cat("Features:", length(feature_cols), "\n")
cat("Classes:", nlevels(sms_data$Class), "\n")

print(table(sms_data$Class))

stopifnot(
  all(as.matrix(sms_data[, feature_cols]) >= 0)
)

stopifnot(
  all(
    as.matrix(sms_data[, feature_cols]) ==
      floor(as.matrix(sms_data[, feature_cols]))
  )
)

# ------------------------------------------------------------
# 8. Dataset specification
# ------------------------------------------------------------

datasets <- list(

  Iris = list(
    data = iris,
    class_col = "Species",
    feature_cols = names(iris)[1:4]
  ),

  Crabs = list(
    data = crabs,
    class_col = "Group",
    feature_cols = c(
      "FL", "RW", "CL", "CW", "BD"
    )
  ),

  SMS = list(
    data = sms_numeric,
    class_col = "Class",
    feature_cols = setdiff(
      names(sms_numeric),
      c("Class", "Split")
    )
  ),

  Newsgroups = list(
    data = newsgroups_numeric,
    class_col = "Class",
    feature_cols = feature_cols
  )

)


