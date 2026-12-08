# kuDIRECT 0.9.7 작동 확인 (2026-12-08)

원본 레포(mschongchulshin/kuDIRECT, master b384c1b, 태그 v0.9.7 = 9a4bac4)는 읽기만 했고 수정하지 않았습니다.

## 환경
| | A: 일반 사용자 설치 | B: 논문 고정 환경 |
|---|---|---|
| 설치 | `pip install git+...kuDIRECT` (master) | `requirements-analysis.txt` 다음 `@v0.9.7` 설치 |
| Python / numpy / pandas / scipy | 3.13.18 / 2.5.5 / **3.1.2** / 1.18.1 | 3.12.3 / 2.5.3 / 2.3.3 / 1.18.1 |

## 결과
| 확인 항목 | 결과 |
|---|---|
| README Quick start (3개 예제) | README와 일치: divergence 30 / not significant 270, taxa lag 2.0, 6쌍 `B later` |
| CLI `first`/`second`, 없는 파일, `--help` ×6 | 정상, 없는 파일은 exit 2 |
| pytest (A) | 511 통과, 8 스킵, 0 실패 (36분) |
| pytest (B) | 511 통과, 8 스킵, 0 실패 (36분) |
| 스킵 8개 | Rscript+limma 2개, `KUDIRECT_REPLICATES_ARCHIVE` 6개 (README에 적힌 대로) |
| 튜토리얼 노트북 (실제 Jupyter 커널, Colab처럼 노트북만 단독 실행) | 끝까지 실행됨, 참조값과 **276/276 일치**, xlsx 19.9 MB, 약 15분 (다른 작업과 CPU를 나눠 씀) |
| A와 B의 GEO 결과 | 모든 출력 파일이 바이트 단위로 동일 |

## GEO: AtGenExpress 저온(GSE5621)과 대조군(GSE5620), 애기장대 shoot/root
- 공통 시점 0.5, 1, 3, 6, 12, 24 h, 시점·그룹당 반복 2개, MAS5 log2, 13,819 probe (최대값이 log2 6 이상인 probe만 남김)
- shoot: divergence 8,532개, root: 6,287개. 실행 시간 27–40초, 경고 0, 허용되지 않는 call 0
- 음성대조(시점마다 R1을 두 그룹 사이에서 맞바꿈): **두 조직 모두 divergence 0 / 13,819**
- 양성대조: CBF1/2/3은 onset이 `began in (0.5, 1]`이고, COR15A·RD29A·KIN1은 3–6 h 이후에 차이가 납니다.
  순서 검정에서 CBF1/2/3 → COR 12쌍이 모두 `B later` (교과서적인 순서와 일치)
- 조직에 의한 효과 수정: 6,521개가 `difference changed`

## 논의할 점
1. **순서 검정의 추정치가 자기 구간 밖에 있음** (`test_order_between_layers`, 기본값 `draw_rule="threshold"`)
   - 점추정은 penalty 적합의 change point이고, 구간(`_lo`, `_hi`)은 threshold draw가 max(2.576, 적합된 step의 절반)을 처음 넘는 시점입니다.
     즉 서로 다른 추정량입니다.
   - GEO shoot 16쌍 중 12쌍에서 `b_minus_a`가 구간 밖에 있습니다. 예: CBF1→KIN1은 추정 2.5, 구간 [11, 11].
   - CBF2→COR47은 추정이 **−0.5**(B가 더 빠름)인데 call은 `B later` (q≈0)입니다.
   - `draw_rule="penalty"`로 바꾸면 위 5쌍 중 `B later` 4쌍이 모두 `not significant`로 바뀝니다.
   - README 시뮬레이션(간격이 고르고 효과가 계단형)에서는 두 정의가 일치하므로 테스트로는 잡히지 않습니다.
2. **divergence time `began in` call이 실제 데이터에서 0건**
   - 튜토리얼 lung RNA/protein 0건, GEO 0건, README 예제 0건 (onset time은 튜토리얼에서 434건)
   - 버그는 아닌 것으로 보입니다. 반복 10개·효과 4 SD 시뮬레이션에서는 60개 중 25개가 나옵니다.
     반복 6개·효과 4 SD에서는 0개입니다.
   - `n_needed`로 물어보면 GEO shoot에 필요한 반복은 그룹·시점당 중앙값 12개입니다 (범위 3–50, 현재 2개).
   - 논문에서 이 검정의 검정력이 낮다는 점을 명시할지 정해야 합니다.
3. **v0.9.7 태그가 master보다 8커밋 뒤처져 있음**: `src/`는 같고, 노트북·README·기대값 TSV·`raw_data_files.tsv`만 다릅니다.
   - Colab 링크는 master 노트북을 열고, 노트북은 `@v0.9.7`을 설치하며 태그에 있는 기대값을 받습니다. 지금은 일치하지만 혼동될 수 있습니다.
   - 레포 Cite 항목에는 "kuDIRECT 0.9.7"이라고 되어 있어서, 두 커밋이 같은 버전을 씁니다.
4. `pandas>=2.2.2`에 상한이 없어 pandas 3.1.2가 설치되지만, 결과는 동일했습니다 (위 표).
5. 결과 해석에서 걸리는 점
   - GEO에서 1,031개 probe가 `difference at 0.5`로 확정되었지만 `pre_existing_call`은 `not significant`입니다. 오류 제어 방식이 다르기 때문입니다.
   - COR15A는 `difference_changed`가 `not significant`인데 `size_changed`로 나옵니다.
   - 사용자에게는 서로 모순되어 보일 수 있습니다.
6. `n_needed=True`는 GEO shoot에서 실행 시간이 40초에서 667초로 늘었습니다 (약 16배, CPU를 나눠 쓰는 상황이었음).

## 파일
- `scripts/`: quickstart.py, geo_cold.py (GEO 분석 전체), order_check.py, order_geo_detail.py, divtime_check.py, nneeded.py
- `geo_results/`: 조직별 call 표, 효과 수정 call 표, CBF와 COR 순서 검정 결과, 실행 로그

---

# 0.9.9 재검증 (2026-12-08)

v0.9.9 태그는 master HEAD 9fd0ec0과 같습니다. 0.9.7 대비 코드 변경은 `layerorder.py`의 순서 점추정 하나입니다.
threshold 점추정은 draw와 같은 규칙으로 바뀌었습니다(0.9.8). penalty 점추정은 draw가 뽑히는 적합 계열(`centre`)에서 계산하도록 바뀌었습니다(0.9.9).

| 확인 항목 | 0.9.9 결과 |
|---|---|
| 설치 (A: Py3.13/pandas 3.1.2, B: 고정 Py3.12/pandas 2.3.3) | 둘 다 성공, `kudirect 0.9.9` |
| Quick start, CLI `first`/`second` | 0.9.7과 바이트 단위로 같음 (A, B 모두) |
| pytest A / B | 513 통과, 8 스킵, 0 실패 (0.9.8에서 추가된 테스트 2개 포함) |
| 튜토리얼 노트북 (Colab처럼 단독 실행, 태그 URL 사용) | 276/276 일치, 순서 검정 시트 말고는 0.9.7과 같음 |
| 태그의 데이터 zip, 기대값 TSV | 레포 사본과 바이트 단위로 같음 |
| GEO `test_intervention` / `test_second_intervention` | 0.9.7과 바이트 단위로 같음, 음성대조 divergence 0 |

## 순서 검정: 점추정이 자기 구간 밖에 있는 경우 (검정된 쌍 기준)

| 데이터 | draw_rule | 0.9.7 | 0.9.8 | 0.9.9 |
|---|---|---|---|---|
| GEO shoot, CBF·ZAT → COR 16쌍 | threshold | 12 | 0 | 0 |
| GEO shoot 16쌍 | penalty | 4 | 4 | 0 |
| GEO root 16쌍 | penalty | 미측정 | 4 | 0 |
| 간격 불균등 시뮬레이션 60쌍 | threshold | 미측정 | 0 | 0 |
| 간격 불균등 시뮬레이션 60쌍 | penalty | 미측정 | 26 | 0 |
| 인플루엔자 WT / IFNAR_KO / receptor | threshold | 447 / 525 / 112 | 3 / 0 / 0 | 3 / 0 / 0 |

- 0.9.7 GEO shoot 16쌍 가운데 3쌍(CBF1/2/3→COR47)은 추정이 0 이하인데 호출은 `B later`였습니다. 0.9.8부터는 0쌍입니다.
- 호출, P, q, 구간은 세 버전 모두 같습니다.
- 인플루엔자의 유의한 쌍(77 / 9 / 2)은 점추정도 세 버전이 같습니다.
- 인플루엔자 WT에 구간 밖으로 남은 3쌍은 같은 규칙 안에서 붓스트랩 5–95% 바깥에 놓인 경우입니다.

## 남은 작은 점
- 문턱을 넘지 못해 점추정이 NaN인 검정된 쌍(인플루엔자 336 / 371 / 300)에는 `layer_order_reason`이 비어 있습니다.
- penalty 점추정이 구간 안에 있는지 확인하는 테스트는 아직 없습니다.
  0.9.8의 테스트는 사용한 penalty 값과 threshold 경로만 확인합니다.
