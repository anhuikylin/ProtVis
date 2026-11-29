# Optional RAW → mzML conversion

In Project init, upload sample information (`sample_id` plus `raw_file` or
`mzml_file`), select the vendor input directory and expand RAW → mzML.
Choose a separate, empty output directory. The module converts only mapped
samples and rejects duplicate output names. `.raw` files and `.d` directories
are accepted; vendor support depends on the installed ProteoWizard reader.

Install the optional process manager and validator:

```r
install.packages(c("processx", "XML"))
```

Windows: install ProteoWizard and select `msconvert.exe` (or put it on PATH).
Linux/macOS: install/start Docker, then install the optional R adapter:

```r
remotes::install_github("tidymass/massconverter")
```

The massconverter adapter creates and records upstream conversion parameters,
then launches the upstream ProteoWizard/Wine image using an argument array
instead of massconverter's shell-string runner. Docker must have access to the
input/output directories. Accept the image's vendor licenses in the interface.
Docker pulls the image on first use; internet access is needed at that point.
Image/platform compatibility must be checked on the target host, particularly
Apple Silicon. Installing ProtVis alone does not install these runtimes.

The protein-search preset writes 64-bit, zlib-compressed mzML, preserves all
MS levels and polarities, and exposes vendor/CWT/no peak picking. Pick the
appropriate method for the instrument and acquisition mode.

Conversion runs outside the Shiny R process, one sample at a time. The table
reports completed/failed/cancelled files. Cancel kills the process tree and,
for Docker, removes the named conversion container. Closing the session also
stops its conversion. Tasks do not resume automatically after a restart.
Existing outputs are never silently reused or overwritten: use a new output
directory for retries. The output directory retains `ProtVis_conversion.rds`,
per-file command/parameter records and `conversion.log`.

After every sample completes, click **Use completed mzML files for Sage**.
ProtVis parses each mzML and checks that it contains spectra and MS2 metadata,
updates the sample mapping and LC-MS directory, and preserves conversion
provenance in the initialized Raw project's metadata. Initialize the Raw
project and continue to Search → Sage. Parsing/MS2 checks do not establish
that centroiding or instrument settings are scientifically appropriate;
inspect representative converted data before a production search.

massconverter is optional (MIT); cite Shen et al., Nature Communications 13,
4365 (2022) when used. ProteoWizard and vendor components retain their own
licenses.
