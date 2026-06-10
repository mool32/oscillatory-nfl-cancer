# Paper 2: Эволюция и взаимодействие осцилляторных систем — структура сессии

**Дата начала:** 2026-03-26
**Контекст:** Расширение framework из Paper 1 (feedback architecture → cancer) на эволюционные, системные и многоклеточные аспекты.

---

## ПРЕДЫДУЩИЕ РЕЗУЛЬТАТЫ (фундамент для Paper 2)

### Слой 1: Базовая физика осцилляторов
**Расположение:** `/Users/teo/Desktop/research/oscillators/`

| Результат | Суть | Ключевое число |
|-----------|------|----------------|
| 14 осцилляторных pathway | Компиляция τ_rise, τ_recovery, T, A | 35 data points |
| 3 механистических кластера | A ≈ 0.31 (transcriptional NF), 0.47 (autorepressive), 0.68 (shuttling) | η² = 0.85 |
| A не зависит от T | Асимметрия определяется топологией, не периодом | r = 0.13 |
| A более консервирован чем T | CV(A) < CV(T) в 5/5 pathways | p53: ΔA = 0.003 mouse vs human при ΔT = 1.6× |
| Модель A = f(n_eff, τ) − 0.03 | First-principles DDE + Gillespie стохастическая поправка | ΔA_stoch = −0.03 |
| Nesting | Hub-and-spoke, не иерархия; θ≥3 при ≥10× separation | — |

### Слой 2: Осцилляторная архитектура → раковые гены (Paper 1 / "Cancer Report")
**Расположение:** `/Users/teo/Desktop/research/coupling_atlas/docs/cancer_oscillatory_report.md`

| Результат | Суть | Ключевое число |
|-----------|------|----------------|
| Rise → oncogene, Recovery → TSG | Главное предсказание framework | OR = 21.4, p < 10⁻⁶ |
| CGC enrichment | 75/157 генов oscillatory pathways в COSMIC | 13.1× vs genome (p = 7.3 × 10⁻⁶⁴) |
| Инверсия p53 и TGF-β | Growth-inhibitory pathways: rise = TSG, recovery = oncogene | 12/12 testable pathways match |
| Divergent predictions | Temporal > biochemical classification | 6/7 correct (oscillatory) vs 0/7 (naive) |
| Prospective predictions | 14 генов не в CGC | 75% accuracy (9/12) |
| Non-oscillatory control | Glycolysis, TCA, chaperones — 41 ген | 0/41 в CGC |
| Sensitivity analysis | τ (delay) — most sensitive parameter | ΔA = ±0.14 при 2× perturbation |
| TCGA bulk variance | Module structure preserved in tumors | Δ(within−between) ≈ 0.22 |

### Слой 3: Энтропийная деградация feedback контуров при старении (Paper 1 / "Entropy")
**Расположение:** `/Users/teo/Desktop/research/oscilatory/results/paper1_manuscript.md`

| Результат | Суть | Ключевое число |
|-----------|------|----------------|
| NF-κB inhibitor-target дивергенция | IκBα entropy ↑, NF-κB entropy ↓ | 78% групп, p = 2.1 × 10⁻¹¹ |
| IκBα — специфический outlier | Среди 26 NF-κB targets | z = 3.75 |
| Upstream стабильность | 15 upstream компонентов стабильны | z = 8.89 |
| Temporal precedence | IκBα первым деградирует | 99% at 18m |
| SEQ > ENZ | Секвестрационные > энзиматические контуры | d = 0.91, p = 0.033 |
| Циркадный контраст | Все 8 генов координированно ↓ | 100% concordance |
| ODE модель | IκBα noise → NF-κB activity 3.1× amplification | 4-var: 3.1×, 7-var: 1.7× |
| Кросс-осцилляторная независимость | Контуры стареют независимо | 73% |ρ| < 0.15 |

### Слой 4: Цитокиновая энтропия при старении (Paper 2 / "Cytokine")
**Расположение:** `/Users/teo/Desktop/research/oscilatory/paper1_paper2_complete_results.md`

| Результат | Суть | Ключевое число |
|-----------|------|----------------|
| Shannon H ↓ с возрастом | Цитокиновый профиль теряет diversity | ρ = −0.178, replicated |
| Phase transition | Компенсация → декомпенсация ~60 лет | Breakpoint 61, ΔAIC = 23.2 |
| Concentration dominance | Не потеря каналов, а «инфляция» доминантных | Rank entropy: ρ = +0.092 |
| ICAM1 driver | NF-κB target — главный driver доминации | 25% → 39% share |
| Not cell composition | CyTOF контроль | β_age +11% after adjustment |

**Мост Paper 1 → Paper 2:** IκBα деградация → тоническая NF-κB → SASP → ICAM1 гиперпродукция → concentration dominance → потеря информационной структуры.

---

## ПЛАН Paper 2: Направления из research_plan_evolution.md

### Направление 1: ЭВОЛЮЦИОННАЯ ИСТОРИЯ (Фазы 1.1–1.5)

**Цель:** Филогенетический возраст feedback loops, корреляция age ↔ A.

| Фаза | Задача | Input | Output | Статус |
|-------|--------|-------|--------|--------|
| 1.1 | Core components 34 loops | Paper 1 pathways | (activator, inhibitor) × 34 + PubMed IDs | 🔲 |
| 1.2 | Ortholog mapping 20 species | Ensembl REST API | Presence/absence matrix 34 × 20 | 🔲 |
| 1.3 | Phylogenetic dating (LCA) | TimeTree + matrix | Age Mya для каждого loop | 🔲 |
| 1.4 | Age vs A correlation | Ages + A values | Spearman ρ, plot | 🔲 |
| 1.5 | Co-evolution within loops | dN/dS Ensembl Compara | Within vs between loop co-evolution | 🔲 |

**Decision Gate 1:** ρ(age, A) > 0? → evolutionary narrative → include in Paper 2.

### Направление 2: ВЗАИМОДЕЙСТВИЕ ОСЦИЛЛЯТОРОВ (Фазы 2.1–2.4)

**Цель:** Дискретные oscillatory modules или entangled network?

| Фаза | Задача | Input | Output | Статус |
|-------|--------|-------|--------|--------|
| 2.1 | Все negative feedback loops из KEGG | 103 KGML files (есть) | List of all loops, lengths, members | 🔲 |
| 2.2 | Loop-loop overlap, modularity | Loop list | Network, Q score, communities | 🔲 |
| 2.3 | Cross-pathway co-variation (scRNA-seq) | CELLxGENE Census | 34×34 correlation matrix | 🔲 |
| 2.4 | Coupled ODE models | BioModels SBML | Coupling effects on A, phase, sync | 🔲 |

**Decision Gate 2:** Q > 0.3? → discrete perceptual units supported.
**Decision Gate 3:** Pathways co-vary beyond random? → coupling real.

### Направление 3: МНОГОКЛЕТОЧНОСТЬ И COMMUNICATION (Фазы 3.1–3.4)

**Цель:** Oscillatory pathways доминируют в inter-cellular communication?

| Фаза | Задача | Input | Output | Статус |
|-------|--------|-------|--------|--------|
| 3.1 | Ligand classification | 34 pathways + UniProt | Oscillatory ligand y/n table | 🔲 |
| 3.2 | CellChat analysis | Published results / Tabula Muris | OR для oscillatory ligands | 🔲 |
| 3.3 | Class I vs II by cell type | GTEx / Census | Class II/I ratio × cell type | 🔲 |
| 3.4 | Spatial synchronization | Published NF-κB traces | Sync vs distance | 🔲 (data availability?) |

**Decision Gate 4:** Oscillatory ligands enriched AND Class II dominates communicating cells?

---

## СВЯЗЬ ПРЕДЫДУЩИХ РЕЗУЛЬТАТОВ С ПЛАНОМ Paper 2

```
                    ┌─────────────────────────┐
                    │  A = f(n_eff, τ) − 0.03 │ ← Базовая физика (Слой 1)
                    │  3 кластера, η²=0.85    │
                    └───────────┬─────────────┘
                                │
              ┌─────────────────┼─────────────────┐
              ▼                 ▼                   ▼
   ┌──────────────────┐ ┌──────────────┐ ┌──────────────────┐
   │ Paper 1: Cancer  │ │ Paper 1:     │ │ PAPER 2:         │
   │ Rise→Onco        │ │ Entropy/Aging│ │ Evolution &      │
   │ Recovery→TSG     │ │ SEQ vuln.    │ │ Multicellularity │
   │ OR=21.4          │ │ IκBα z=3.75  │ │                  │
   └──────┬───────────┘ └──────┬───────┘ └──────────────────┘
          │                    │              │    │    │
          │                    │         Напр.1 Напр.2 Напр.3
          │                    │           │     │     │
          │                    │         Age↔A  KEGG  CellChat
          │                    │         Ortho  Q>0.3 ClassI/II
          │                    │         dN/dS  scRNA spatial
          │                    │
          └────────┬───────────┘
                   ▼
          ┌──────────────────┐
          │ Cytokine entropy │ ← Тканевое последствие
          │ Phase transition │
          │ ICAM1 dominance  │
          └──────────────────┘
```

### Какие данные из предыдущих результатов ИСПОЛЬЗУЮТСЯ в Paper 2:

1. **14 A values** из Слоя 1 → Фаза 1.4 (age vs A correlation)
2. **34 pathways + rise/recovery gene lists** из Cancer Report → Фазы 1.1, 2.3, 3.1, 3.3
3. **103 KEGG KGML files** (уже скачаны) → Фаза 2.1
4. **3 кластера (Class I/II)** из Слоя 1 → Фаза 3.3
5. **SEQ vs ENZ classification** из Entropy paper → контекст для Направления 1 (какие loops более robust evolutionary?)

---

## ПРИОРИТЕТЫ И ПОРЯДОК РАБОТЫ

### Неделя 1: Направления 1 + 2 параллельно
- **1.1** (loop components) — быстрая таблица, 34 pairs
- **2.1** (KEGG loop extraction) — computational, Python/NetworkX

### Неделя 2: Dating + Modularity
- **1.2–1.3** (orthologs + dating) — Ensembl API
- **2.2** (modularity) — зависит от 2.1

### Неделя 3: Key tests
- **1.4** (age vs A) — DECISION GATE 1
- **2.3** (scRNA-seq cross-pathway) — CELLxGENE
- **3.1–3.2** (ligand classification + CellChat)

### Неделя 4: Deep analyses + integration
- **1.5** (co-evolution)
- **2.4** (coupled ODEs)
- **3.3** (Class I/II by cell type)

### Неделя 5: Gates evaluation + paper scope decision

---

## ФАЙЛЫ ПРОЕКТА

### Манускрипты
- Cancer report: `coupling_atlas/docs/cancer_oscillatory_report.md`
- Entropy manuscript: `oscilatory/results/paper1_manuscript.md`
- Полная сводка: `oscilatory/paper1_paper2_complete_results.md`

### Данные
- Cancer analysis: `coupling_atlas/results/step31_cancer/`
- Entropy results: `oscilatory/results/entropy/`
- KEGG KGML files: `coupling_atlas/` (103 pathways)
- Oscillator compilation: `oscillators/compass_artifact_*.md`

### Скрипты
- `oscillators/first_principles_A.py` — A calculations
- `oscillators/gillespie_and_predictions.py` — Gillespie validation
- `coupling_atlas/results/step31_cancer/expanded_pathway_analysis.py` — Cancer analysis
