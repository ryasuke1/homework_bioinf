# Вариант 7 — домашнее задание 4

Полный пакет результатов находится в этой папке.

- `student_07.vcf` — исходные 50 SNV из `variants.zip`.
- `variant7_annotations.tsv` — основная таблица на 50 вариантов: VEP, частоты gnomAD v4.1.2, точное совпадение аллеля и интерпретация ClinVar.
- `VEP_results.tsv` и `VEP_results.vcf` — полный экспорт Ensembl VEP со всеми транскриптами; рядом сохранены gzip-версии.
- `ClinVar_results.json` — поисковый ответ ClinVar E-utilities и найденные VCV summaries.
- `gnomAD_v4.json` — ответы GraphQL gnomAD по точным GRCh38 allele ID.
- `short_report.md` — краткий отчёт с анализом трёх missense вариантов.

## Сводка

50 уникальных вариантов: 11 на chr21 и 39 на chr22; переходы 43, трансверсии 7. По выбранному VEP-правилу 29 вариантов имеют missense-компонент; 21 — synonymous. ClinVar: 16 точных аллельных совпадений из 50. gnomAD: найдены 49 вариантов; AF доступна для 48 экзомных и 48 геномных записей.

## Происхождение данных

- Ensembl VEP web, GRCh38.p14, GENCODE 50, VEP 116.2; задание `1g7JyMdYGNzEHA`, 2026-11-02.
- ClinVar E-utilities, поиск по 50 rsID и сверка canonical SPDI с хромосомой, позицией, REF и ALT VCF; дата доступа 2026-11-02.
- gnomAD web GraphQL, gnomAD v4.1.2 / `gnomad_r4`, GRCh38; 50 точных allele ID в пяти пакетах по 10; дата доступа 2026-11-02.
