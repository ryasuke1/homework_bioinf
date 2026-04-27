# Домашнее задание 1

## 1. Фенотип и краткое описание

В качестве фенотипа выбран **окулокутанный альбинизм** (`oculocutaneous albinism`, `OMIM phenotypic series PS203100`).

Краткое описание: это группа наследственных состояний, при которых снижается синтез меланина. Поэтому у пациента наблюдаются гипопигментация кожи, волос и глаз, а также офтальмологические нарушения: сниженная острота зрения, нистагм, косоглазие и светобоязнь. Для большинства форм характерен аутосомно-рецессивный тип наследования.

Для анализа выбраны два гена человека, связанные с этим фенотипом:

- `TYR` -> тип OCA1
- `OCA2` -> тип OCA2

В качестве модельного организма выбрана **мышь** (`Mus musculus`), потому что для обоих генов есть хорошо описанные ортологи:

- `TYR` (human) <-> `Tyr` (mouse)
- `OCA2` (human) <-> `Oca2` (mouse)

## 2. Последовательности

Для межвидового сравнения использованы **CDS из RefSeq mRNA**, а не полные геномные локусы: кодирующие последовательности ортологов напрямую сопоставимы и не искажаются различиями в длине интронов и UTR.

Использованные accession-ы:

- `TYR`, человек: `NM_000372.5`, CDS 1590 п.н.
- `Tyr`, мышь: `NM_011661.6`, CDS 1602 п.н.
- `OCA2`, человек: `NM_000275.3`, CDS 2517 п.н.
- `Oca2`, мышь: `NM_021879.3`, CDS 2502 п.н.

FASTA-файлы:

- [fasta/TYR_NM_000372.5_cds.fasta](/Users/ocirhubanov/homework_bioinf/fasta/TYR_NM_000372.5_cds.fasta)
- [fasta/Tyr_NM_011661.6_cds.fasta](/Users/ocirhubanov/homework_bioinf/fasta/Tyr_NM_011661.6_cds.fasta)
- [fasta/OCA2_NM_000275.3_cds.fasta](/Users/ocirhubanov/homework_bioinf/fasta/OCA2_NM_000275.3_cds.fasta)
- [fasta/Oca2_NM_021879.3_cds.fasta](/Users/ocirhubanov/homework_bioinf/fasta/Oca2_NM_021879.3_cds.fasta)

## 3. Парные выравнивания

Использованы два инструмента:

- `EMBOSS Needle` - глобальное выравнивание
- `EMBOSS Water` - локальное выравнивание

Файлы выравниваний:

- [alignments/needle/TYR_Tyr_needle.txt](/Users/ocirhubanov/homework_bioinf/alignments/needle/TYR_Tyr_needle.txt)
- [alignments/water/TYR_Tyr_water.txt](/Users/ocirhubanov/homework_bioinf/alignments/water/TYR_Tyr_water.txt)
- [alignments/needle/OCA2_Oca2_needle.txt](/Users/ocirhubanov/homework_bioinf/alignments/needle/OCA2_Oca2_needle.txt)
- [alignments/water/OCA2_Oca2_water.txt](/Users/ocirhubanov/homework_bioinf/alignments/water/OCA2_Oca2_water.txt)

Сводная таблица метрик:

| Пара | Инструмент | Длина выравнивания | Identity | Gaps | Score |
| --- | --- | ---: | ---: | ---: | ---: |
| `TYR` / `Tyr` | Needle | 1613 | 1350/1613 = 83.7% | 34/1613 = 2.1% | 5712.5 |
| `TYR` / `Tyr` | Water | 1613 | 1350/1613 = 83.7% | 34/1613 = 2.1% | 5712.5 |
| `OCA2` / `Oca2` | Needle | 2576 | 2023/2576 = 78.5% | 133/2576 = 5.2% | 8083.5 |
| `OCA2` / `Oca2` | Water | 2576 | 2023/2576 = 78.5% | 133/2576 = 5.2% | 8083.5 |

Таблица в виде TSV:

- [results/alignment_metrics.tsv](/Users/ocirhubanov/homework_bioinf/results/alignment_metrics.tsv)

## 4. Оценка качества выравниваний

Основные наблюдения:

- Ортологическая пара `TYR/Tyr` консервативнее, чем `OCA2/Oca2`: identity выше (`83.7%` против `78.5%`), а доля гэпов ниже (`2.1%` против `5.2%`).
- Для обеих пар `Needle` и `Water` дали одинаковый результат. Это означает, что сходство распределено практически по всей длине CDS, а не ограничено коротким локальным участком.
- Иначе говоря, локальный алгоритм Smith-Waterman не нашёл "лучший маленький фрагмент", отличный от полного выравнивания: лучшим локальным решением оказался тот же самый почти полноразмерный ортологический матч.

Какое выравнивание считаю лучшим:

- Для этой задачи лучшим считаю результат `Needle`.
- Причина: в задании сравниваются **ортологические гены целиком**, а `Needle` изначально оптимизирует **глобальное** выравнивание по всей длине последовательностей.
- `Water` здесь полезен как контроль: он подтвердил, что внутри CDS нет более сильного локального соответствия, чем полное ортологическое выравнивание.

Итог:

- `TYR/Tyr` - хорошее выравнивание, высокая консервативность.
- `OCA2/Oca2` - тоже качественное выравнивание, но консервативность ниже и инделов больше.
- Для интерпретации эволюционного сходства полных CDS в этом задании глобальный `Needle` наиболее уместен.

## 5. Воспроизводимость

Скрипт для повторной сборки артефактов:

- [scripts/build_assignment.py](/Users/ocirhubanov/homework_bioinf/scripts/build_assignment.py)

Запуск:

```bash
python3 scripts/build_assignment.py
```

Скрипт скачивает CDS из NCBI и отправляет job-ы в REST API EMBL-EBI. Из-за очереди на стороне сервиса повторный прогон может занимать несколько минут.

## 6. Источники

- JAX Disease Ontology Browser: https://informatics.jax.org/disease/DOID:0050632
- MedlinePlus Genetics, Oculocutaneous albinism: https://medlineplus.gov/genetics/condition/oculocutaneous-albinism/
- NCBI Gene `TYR`: https://www.ncbi.nlm.nih.gov/gene/7299
- NCBI Gene `OCA2`: https://www.ncbi.nlm.nih.gov/gene/4948
- NCBI Gene `Tyr`: https://www.ncbi.nlm.nih.gov/gene/22173
- NCBI Gene `Oca2`: https://www.ncbi.nlm.nih.gov/gene/18431
- NCBI Nucleotide `NM_000372.5`: https://www.ncbi.nlm.nih.gov/nuccore/NM_000372
- NCBI Nucleotide `NM_011661.6`: https://www.ncbi.nlm.nih.gov/nuccore/NM_011661
- NCBI Nucleotide `NM_000275.3`: https://www.ncbi.nlm.nih.gov/nuccore/NM_000275
- NCBI Nucleotide `NM_021879.3`: https://www.ncbi.nlm.nih.gov/nuccore/NM_021879
- EMBL-EBI Job Dispatcher documentation: https://ebi-biows.gitdocs.ebi.ac.uk/documentation/
