# R55 · 독창성 판단과 독립 검토

**결론** — 현재 방어 가능한 기여 후보는 위치별 오류 신호, 동점 규칙을 반영한 경쟁 쌍의 조건부 확률 경계, 순위에 의한 불가능 조건을 하나의 검증 문제에 연결한 것이다. 수학적 도구 각각의 원천적 신규성이나 범용 예측 성능의 우위는 확인되지 않았다. 독립 오류를 실제 장치의 물리 모형으로 해석하거나 새로운 암호 해독 기록으로 제시할 근거가 없다.

## 선행연구와 비교

2026년 12월 13일 공개 원문과 초록에서 noisy Simon, Simon period success probability, phase damping Hamming distance, random linear code minimum distance, pairwise independent union, finite blocklength tie-breaking을 교차 검색했다. 아래 링크는 검토한 출처다. 전 문헌과 특허를 망라한 우선권 조사는 아니다.

| 문헌 | 이미 알려진 내용 | R55에서 구분할 점 |
|---|---|---|
| [May·Schlieper·Schwinger, Noisy Simon Period Finding](https://arxiv.org/abs/1910.00802) | 잡음이 있는 Simon 측정을 패리티 오류 문제로 연결한다. | 특정 회로의 위치별 위상 반전에서 시작해 고정된 행 수와 판정 규칙까지 연결한다. |
| [Albash·Lidar, Decoherence in adiabatic quantum computation](https://arxiv.org/pdf/1503.08767#page=12) | 국소 위상 감쇠와 기저 상태 사이 해밍 거리의 관련성을 다룬다. | 연속시간 물리 모형과 R55의 이산 게이트 모형에는 차이가 있다. 비트 차이와 위상 손실의 연결 자체는 선례가 있다. |
| [Haim·Kochman·Erez, The Importance of Tie-Breaking in Finite-Blocklength Bounds](https://arxiv.org/abs/1302.2183) | 동점 처리가 짧은 부호의 오류 경계에 미치는 영향을 분석한다. | 고정 정수 순서에서 참 후보보다 작은 후보가 우선하는 규칙을 사용했다. 무작위 동점 처리에 같은 순위 보조정리를 적용할 수 없다. |
| [Hao 외, Distribution of the minimal distance of random linear codes](https://arxiv.org/abs/1912.12833) | 무작위 선형 부호의 최소 거리를 독립 이항변수의 극값과 비교한다. | 참 패리티에 조건화한 경쟁 쌍의 곱 근사는 별도 검증이 필요하다. R55에서 유한 표본 반례를 찾았다. |
| [Ramachandra·Natarajan, Tight Probability Bounds with Pairwise Independence](https://arxiv.org/abs/2006.00516), [de Caen, A lower bound on the probability of a union](https://doi.org/10.1016/S0012-365X(96)00107-0) | 쌍별 독립 사건의 합집합 상한과 교집합 정보를 이용한 하한은 기존 확률론에 속한다. | 이 경계들을 조건부 경쟁 쌍에 적용했다. 결합 자체의 최초성은 미확인이다. |
| [Singkanipa·Kasatkin·Lidar, 2026 원고](https://arxiv.org/abs/2604.27457), [Köhler 외, 2026 원고](https://arxiv.org/abs/2604.25509), [Kim 외, 2026 원고](https://arxiv.org/abs/2607.18340) | 제한된 Simon 문제의 컴파일과 IBM 장비에서의 구조적 주기 복원 사례가 있다. | 실제 장치에서의 사용량·성공률과 R55의 조건부 예측 오차는 직접 비교할 수 없다. |

R54에서 사용한 균일한 반전 확률의 가시도 식은 그대로 선행 작업으로 취급한다. R55의 출력은 성공률 예측과 조건부 범위다. 독립 경쟁 후보 근사도 후속 평균 오차가 2.377%p로 경쟁 쌍 근사의 2.378%p와 사실상 같았다. 정밀한 경계가 유용하다는 주장과 점추정이 가장 좋다는 주장을 구분해야 한다.

## 독립 AI 동료 평가 두 건

서로 독립된 읽기 전용 Codex 세션을 사용했다. 평가자들은 제공한 원고와 코드를 정적으로 검토했다. 실제 수치 재실행과 문헌 대조는 주 연구 작업에서 수행했다. 평가 당시의 원문을 아래에 연결했다. 외부 학술 심사나 사람 연구자의 검토는 받지 않았다.

1. [수학 검토 원문](review/math-ko.txt) — 전체 참 패리티 순서에 먼저 조건화하는 증명과 동점 임계값, 2차 모멘트 경계는 타당하다고 판단했다. 모든 반전 확률의 범위, 정확히 두 경로만 충돌하는 조건과 주기 분포의 전이 한계를 [이론 노트](THEORY.md)에 명시했다.
2. [방법론 검토 원문](review/method-ko.txt) — 순위 보조정리를 확인하고 시뮬레이터가 분석과 같은 패리티 구조를 공유한다는 한계를 지적했다. 30개 회로 × 48개 주기의 충돌 조건과 22큐비트 회로 8건의 상태벡터를 추가로 대조했다. 각 출력의 최대 오차는 5.43×10⁻²⁰ 미만이다. 선택된 오류 패턴의 가시도가 0 또는 1에 한정됐으므로 중간 가시도의 장치 검증까지 입증하지 않는다. 주기 재사용을 반영한 묶음 재표집과 144개 추가 미사용 주기 재검증을 실시했다. [상태벡터 자료](out/statecheck.json)와 [재검증 자료](out/replication.json)를 참조할 수 있다.

## 판정과 다음 검증

현재 원고는 반례와 실패한 주분석을 공개하는 연구노트로 적합하다. 독창성을 더 검토하려면 같은 정수 동점 규칙의 무작위 이진 행렬 순위 결과를 부호이론 전문가와 대조하고, 실제 배치에 맞춘 비대칭 판독 및 상관 오류에서 미리 고정한 예측을 평가해야 한다. 입력 분포, 회로군과 잡음 모형을 동시에 바꾸면 실패 원인을 분리하기 어렵다. 우선 한 가지씩 바꾸고, 간단한 대조군을 유지한다.
