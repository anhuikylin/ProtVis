# Base R image
FROM r-base:latest

WORKDIR /app

# Install prebuilt sass dependency required by bslib
RUN apt-get update && \
    apt-get install -y --no-install-recommends r-cran-sass && \
    rm -rf /var/lib/apt/lists/*

COPY . .

# Install required Shiny and bslib packages and verify availability
RUN R -e "repos <- 'https://mirrors.tuna.tsinghua.edu.cn/CRAN/'; \
  if (!requireNamespace('sass', quietly = TRUE)) install.packages('sass', repos = repos); \
  install.packages(c('bslib', 'shiny'), repos = repos); \
  stopifnot(requireNamespace('sass', quietly = TRUE), requireNamespace('bslib', quietly = TRUE), requireNamespace('shiny', quietly = TRUE))"

EXPOSE 3838

CMD ["R", "-e", "shiny::runApp('/app', host='0.0.0.0', port=3838)"]
