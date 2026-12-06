# WHO ICTRP exports

The ICTRP web service is available only to partner organisations, so ICTRP records are imported from files you export yourself:

1. Go to https://trialsearch.who.int/ and search, e.g. `actinic keratosis OR squamous cell carcinoma of skin OR Bowen`.
2. Use the export option and save the results as **XML** (or CSV).
3. Put the file in this folder (any name ending in `.xml` or `.csv`) and commit it.

Every run reads all files here. Records already held from ClinicalTrials.gov or EU CTIS (same NCT id, EU CT number or title) are skipped; the rest are added with `source = 'ictrp'` and tagged like any other trial.
