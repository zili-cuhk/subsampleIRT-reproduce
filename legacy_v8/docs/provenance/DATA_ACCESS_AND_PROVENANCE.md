# Data and external-code access

## PISA 2022

The reproduction archive does not redistribute raw student-level PISA files or
derived person-level R objects. Obtain the official PISA 2022 cognitive and
student-questionnaire SPSS archives from:

<https://www.oecd.org/en/data/datasets/pisa-2022-database.html>

The files used for the formal analysis were:

| Archive | Bytes | SHA-256 |
|---|---:|---|
| `STU_COG_SPSS.zip` | 480,779,795 | `47760B941E2A413A75512D56D304EEFED4773997A481026960AFBAF5489C6204` |
| `STU_QQQ_SPSS.zip` | 682,364,259 | `24EE020CD6315D8ACA52E07FD9AAEF21CBF4F9E5B21601734B4EE6D0928A0905` |

Extract the corresponding SAV files to:

```text
real_data_audit/pisa2022_cognitive/CY08MSP_STU_COG.SAV
real_data_audit/pisa2022_questionnaire/CY08MSP_STU_QQQ.SAV
```

The official PISA 2022 Technical Report is available from:

<https://www.oecd.org/content/dam/oecd/en/publications/reports/2024/03/pisa-2022-technical-report_599753f0/01820d6d-en.pdf>

## Feng--Cai modified EM

The diagnostic comparison used the unmodified public repository linked by the
published article:

<https://github.com/teannafeng/paper-brm-modified-em>

The downloaded `main` archive used locally had SHA-256:

```text
5456CB0128E7E3BC6056219A8F6D8525A9AC1196EC884BC2E9BC2F24A6DAC419
```

Upstream source is not duplicated in the shareable reproduction archive. Place
an unmodified checkout at
`baseline_external/source/paper-brm-modified-em-main/` before running the
wrapper. The isolated audit environment used NumPy 2.2.3, SciPy 1.15.2, and
Numba 0.61.2.

