import csv, re

# Load existing 172 variant features (with FoldX DDG)
features_172 = []
with open('data/processed/features_172_variants.csv') as f:
    for r in csv.DictReader(f):
        features_172.append(r)

# Create lookup key: gene + position
existing = set()
for r in features_172:
    m = re.match(r'p\.([A-Z][a-z]?)(\d+)([A-Z][a-z]?)', r['Mutation'])
    if m:
        key = (r['Gene'], int(m.group(2)))
        existing.add(key)

print(f"Existing 172 variant unique positions: {len(existing)}")

# Load new ClinVar high-conf
new_variants = []
with open('data/processed/clinvar_missense_highconf.csv') as f:
    for r in csv.DictReader(f):
        new_variants.append(r)

new_keys = set()
for r in new_variants:
    key = (r['Gene'], int(r['_pos']))
    new_keys.add(key)

# Overlap
overlap = existing.intersection(new_keys)
only_old = existing - new_keys
only_new = new_keys - existing

print(f"Overlap (both sets): {len(overlap)}")
print(f"Only in 172 set:    {len(only_old)}")
print(f"Only in new ClinVar: {len(only_new)}")
print(f"Total unique:       {len(existing.union(new_keys))}")

# Show some overlaps
print(f"\n=== Sample overlapping positions ===")
for g, pos in list(overlap)[:10]:
    old_var = [r for r in features_172 if (r['Gene'], int(re.match(r'p\.([A-Z][a-z]?)(\d+)([A-Z][a-z]?)', r['Mutation']).group(2))) == (g, pos)]
    new_var = [r for r in new_variants if (r['Gene'], int(r['_pos'])) == (g, pos)]
    print(f"  {g} pos={pos}: old={old_var[0]['Mutation'] if old_var else '?'}, new={new_var[0]['AA_Change'] if new_var else '?'}")

# For the overlapping ones, we have FoldX DDG. How many have DDG?
print(f"\n=== Checking DDG availability for overlap ===")
ddg_count = 0
for r in features_172:
    m = re.match(r'p\.([A-Z][a-z]?)(\d+)([A-Z][a-z]?)', r['Mutation'])
    if m:
        key = (r['Gene'], int(m.group(2)))
        if key in overlap and r.get('DDG_Precise'):
            ddg_count += 1
print(f"Overlap variants with DDG: {ddg_count}")
