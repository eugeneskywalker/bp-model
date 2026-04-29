# Архитектура PK/PD-надстройки над моделью Кутумовой 2021

**Дата:** 2026-04-20.
**Источники:** Kutumova 2022 (методология PD-эффектов), наш `pk_parameters.json` (PK), inspection модели (SBML ID параметров).

## 1. Общий подход

**Варианты интеграции:**

**(a) Модификация SBML через libSBML.** Добавляем в `data/CVS model flat.xml` новые `parameters` для препаратов (A_gut, C_plasma, C_active_metabolite), новые `rate rules` для PK-ODE, и модифицируем существующие параметры-мишени через `assignment rules` вида `c_ACE_effective = c_ACE_baseline * (1 - Emax * C^n / (IC50^n + C^n))`. Дозы — через SBML `events` `at time == 0, 24*3600, 48*3600 then A_gut = A_gut + dose`.

Плюсы: самодостаточная модель, воспроизводимость, один SBML-файл можно отдать другому инструменту (COPASI, BioUML). Симулятор сам считает с нужным шагом. Не нужно ручное переключение решателя при дозах.
Минусы: изменения SBML труднее отлаживать (ошибки unit-checking, сложнее читать diff), каждое изменение PD-параметра требует пересборки модели. Плохо масштабируется на много препаратов/сценариев.

**(b) Python-обёртка поверх Tellurium.** PK решаем отдельно в `scipy.integrate.solve_ivp` (или аналитически, как 1-компартмент с нулевым порядком всасывания). В Tellurium в цикле `for t in steps: rr.setValue(target_param, baseline * (1 - E(C(t)))); rr.simulate(t, t+dt)`. Дозы — как добавка к A_gut перед соответствующим шагом.

Плюсы: быстро менять сценарии, удобно пробовать разные PD-формулы без перекомпиляции SBML, проще отладка (всё в Python), легко параметризовать для серии экспериментов и для фитинга. Нет риска сломать базовую модель.
Минусы: шаг setValue должен быть маленьким, иначе эффект ступенчатый (внутри шага параметр константа). Нужно следить, чтобы шаг интегратора был >= шага setValue. Менее переносимо между инструментами.

**(c) Гибрид.** PK-переменные и assignment rules для PD-множителей включаем в SBML один раз (делая его самодостаточным), но events для доз и любые дальнейшие модификации параметров делаем из Python (`rr.setValue`). Дозирование остаётся управляемым без редактирования XML; PD-уравнения при этом в SBML и видны любому инструменту.

**Рекомендация: начать с (b) — Python-обёртка.** Причины:
1. Сейчас мы на этапе проектирования и подгонки под клинические данные — нужна скорость итераций.
2. Базовая модель из статьи Кутумовой 2021 должна оставаться неизменной для воспроизводимости; любые PK/PD-изменения — в отдельном слое.
3. Шаг симуляции CVS-модели всё равно мелкий (0.1-1 с, сердечный цикл), а PK изменяется медленно (часы) — ступенчатость от setValue на шаге 1-10 с клинически незаметна.
4. Когда дизайн стабилизируется, можно экспортировать финальную версию в вариант (c), чтобы отдать миру как один SBML.

## 2. PK-модель

Все препараты — перорально, once-daily. Стандартные 1-компартментные уравнения с first-order absorption. Время здесь в часах; в симуляции CVS время в секундах, делаем перевод при подаче C(t) в rr.setValue.

### Эналаприл (пролекарство + метаболит, sequential 1-compartment)

Параметры из `pk_parameters.json`: F=0.60, ka=1.0 1/h, для конверсии prodrug -> active используем `k_conv = 0.7 1/h` (из notes), ke_enalaprilat = 0.063 1/h (t1/2 = 11 ч), Vd_enalaprilat = 100 L.

    dA_gut / dt       = -ka * A_gut
    dA_enalapril / dt =  F * ka * A_gut - k_conv * A_enalapril
    dA_enalaprilat/dt =  k_conv * A_enalapril - ke * A_enalaprilat
    C_enalaprilat     =  A_enalaprilat / Vd

Дозы добавляются в `A_gut` как импульс. Начальная масса таблетки (10 мг = 10000 мкг, пересчёт в нужные единицы на этапе кодирования).

### Азилсартан (single 1-compartment)

F=0.60, ka=1.4 1/h, ke=0.063 1/h, Vd=16 L. Medoxomil-гидролиз считаем мгновенным (t1/2 < 5 мин, пренебрегаем).

    dA_gut / dt      = -ka * A_gut
    dA_azilsartan/dt =  F * ka * A_gut - ke * A_azilsartan
    C_azilsartan     =  A_azilsartan / Vd

### Амлодипин (single 1-compartment, очень медленная кинетика)

F=0.74, ka=0.25 1/h, ke=0.0173 1/h (t1/2 ~40 ч), Vd=1470 L.

    dA_gut / dt      = -ka * A_gut
    dA_amlodipine/dt =  F * ka * A_gut - ke * A_amlodipine
    C_amlodipine     =  A_amlodipine / Vd

Стационар достигается за 7-10 дней накопления — это важно учесть при выборе длительности симуляции для амлодипина (симулировать не 24 ч, а 2-3 недели для полноценной PD-оценки).

## 3. PD-связь с моделью Кутумовой

Мультипликативный паттерн (шаблон из Kutumova 2022), но с динамической концентрацией вместо дозы:

    E(C) = Emax * C^n / (IC50^n + C^n)           (Hill)
    param_effective(t) = param_baseline * (1 - E(C(t)))

### Эналаприл -> ACE

- **Мишень:** `Angiotensin__c_ACE` (базовое значение 0.901667 per_min)
- **Формула:** `c_ACE_eff(t) = 0.901667 * (1 - 0.90 * C_ea(t) / (IC50_plasma + C_ea(t)))`
- **Параметры:** Emax=0.90, IC50 ~ 5 нг/мл (плазменная шкала, см. notes в pk_parameters), Hill=1.

### Азилсартан -> AT1

- **Мишень:** `Angiotensin__c_AT1` (базовое значение 0.196667 per_min)
- **Формула:** `c_AT1_eff(t) = 0.196667 * (1 - 0.95 * C_azi(t)^1.5 / (IC50^1.5 + C_azi(t)^1.5))`
- **Параметры:** Emax=0.95, IC50 ~ 1.4 нг/мл, Hill=1.5.

### Амлодипин -> сосудистое сопротивление (4 точки приложения по Кутумовой 2022)

SBML-идентификаторы в нашей flat-модели и паттерн умножения:

| Мишень | SBML ID | Baseline | Поправка на амлодипин |
|---|---|---|---|
| Afferent arteriole | `Glomerular_filtration__R_aa_0` | 9.3173e+06 mmHg_min_per_L | R_eff = R * (1 - 0.413 * E_norm(C)) |
| Efferent arteriole | `Glomerular_filtration__R_ea_0` | 4.0073e+07 mmHg_min_per_L | R_eff = R * (1 - 0.107 * E_norm(C)) |
| Interlobar/arcuate | `Glomerular_filtration__R_preglom_0` | 10 mmHg_min_per_L | R_eff = R * (1 - 0.413 * E_norm(C)) |
| Systemic microvessels | `Systemic_microvessels__Y_ALVL0` | 1.363 mL_per_s_per_mmHg | **Y_eff = Y / (1 - 0.107 * E_norm(C))** (это проводимость, не сопротивление — умножаем в обратную сторону, эквивалент R*(1-0.107*E)) |

где `E_norm(C) = E_max * C^n / (EC50^n + C^n)` нормирован так, что при C=Cmax_5mg=4 нг/мл E_norm = 1.0 (т.е. коэффициенты 0.413/0.107 — это значения E_D из 2022 на терапевтической дозе 5 мг, а наша E_norm восстанавливает dose-response вокруг них). Параметры PD из pk_parameters: Emax=0.30 на TPR в целом (это фракционное снижение), EC50=3 нг/мл, Hill=1.

**ВАЖНО:** `Systemic_microvessels__Y_ALVL0` — это **проводимость** (G, единицы mL_per_s_per_mmHg), а не сопротивление. Если вазодилатация снижает R на 10.7%, то Y возрастает на соответствующую долю: `Y_new = Y_old / (1 - 0.107)`. Это нужно корректно отразить в коде.

**Каскад к R_aa и R_ea:** посмотреть в assignment rules — `R_aa` и `R_ea` могут быть выражены через `R_aa_0 * beta_rsna * sigma_myo * Psi_*`, и нам нужно трогать именно _0-версию, чтобы не сломать регуляторные контуры. Проверено для R_preglom в model_inspection.txt (строка 376) — именно так и устроено.

## 4. Режим дозирования

Реализация: **импульсные изменения через setValue в симуляционном цикле** (вариант b).

Псевдокод:

    dose_times_h = [0, 24, 48, ...]            # часы приёма таблеток
    dose_mg      = 10                          # доза эналаприла
    dt_sim_s     = 10                          # шаг PD-обновления (секунды)
    t_end_s      = 7 * 24 * 3600               # 7 суток

    # состояние PK (Python, в часах):
    pk_state = [A_gut=0, A_enalapril=0, A_enalaprilat=0]

    rr.reset()
    t_s = 0
    for step in range(int(t_end_s / dt_sim_s)):
        t_h = t_s / 3600
        # 1. проверяем, было ли дозирование в этом интервале
        for td in dose_times_h:
            if t_h - dt_sim_s/3600 < td <= t_h:
                pk_state[A_gut] += dose_mg * 1000  # мкг
        # 2. обновляем PK на интервал dt_sim_s (аналитически или solve_ivp)
        C_ea = advance_pk(pk_state, dt_sim_s/3600)
        # 3. обновляем параметр модели
        rr.setValue('Angiotensin__c_ACE', 0.901667 * (1 - Emax * C_ea / (IC50 + C_ea)))
        # 4. интегрируем CVS на dt_sim_s
        rr.simulate(t_s, t_s + dt_sim_s, 2)
        t_s += dt_sim_s

**Шаг симуляции.** CVS-модель имеет быструю динамику сердечного цикла (~1 Гц, т.е. ~1 с). Шаг интегратора Tellurium CVODE адаптивный и внутри одного `simulate(t, t+dt)` делает много подшагов. Нам важен только шаг **setValue-обновления** — он должен быть таким, чтобы PK-концентрация внутри шага менялась мало. C(t) эналаприла имеет самую быструю фазу подъёма с ka=1 1/h, т.е. характерное время ~1 ч = 3600 с. Шаг `dt_sim_s = 10 с` даёт 0.3% изменения C за шаг — более чем достаточно. Для амлодипина можно увеличить до 60 с. Для сохранения точности сердечного цикла ограничимся `dt_sim_s <= 10 с`.

**Альтернатива через SBML events** (вариант c, на будущее):

    <event>
      <trigger>time >= 0 && time < 1</trigger>
      <listOfEventAssignments>
        <eventAssignment variable="A_gut">A_gut + dose_mg * 1000</eventAssignment>
      </listOfEventAssignments>
    </event>

В CVS-модели уже есть 10 events (из inspection), они работают — паттерн известен.

## 5. Валидация нашей PK/PD-реализации

**Уровень 1: PK-профиль.** Запускаем только PK (без подключения к CVS) для одной дозы и сверяем с литературой:

| Препарат | Доза | Ожидаемый Cmax | Ожидаемый Tmax | Ожидаемый t1/2 |
|---|---|---|---|---|
| Эналаприл (enalaprilat) | 10 мг PO | 60 нг/мл (+/-30%) | 3.5 ч (+/-1 ч) | 11 ч |
| Азилсартан | 40 мг PO | 320 нг/мл (+/-30%) | 2 ч (+/-1 ч) | 11 ч |
| Амлодипин | 5 мг PO | 4 нг/мл single / 6 нг/мл ss | 8 ч (+/-2 ч) | 40 ч |

Тест: `src/experiments/exp_01_pk_profile_check.py` запускает каждый препарат один раз на 3*t1/2 и выводит C(t), Cmax, Tmax, AUC, сверяет с таблицей.

**Уровень 2: PD-ответ (изменение MAP).** Подключаем PK к CVS и симулируем 2-4 недели ежедневного дозирования:

| Схема | Ожидаемое dMAP (клиника) |
|---|---|
| Эналаприл 10 мг x 1/сут | -8...-12 mmHg |
| Эналаприл 20 мг x 1/сут | -10...-15 mmHg (Nedogoda 2013) |
| Амлодипин 5 мг x 1/сут | -10...-13 mmHg (Porthan 2009) |
| Азилсартан 40 мг x 1/сут | -12...-16 mmHg (FDA label Edarbi) |

Тест: `src/experiments/exp_02_steady_state_bp.py` — сравниваем MAP в день 0 (90 mmHg) и на 14-21 день, проверяем что дельта попала в клинический диапазон. Сверяемся также с Figure 5 Kutumova 2022 для эналаприла/амлодипина (они дают отдельно dSBP и dDBP на 4 нед).

**Уровень 3 (опционально, позже): временной профиль.** После каждой дозы должен быть характерный провал MAP через Tmax с возвратом. Для амлодипина провал почти отсутствует (плоский профиль), для эналаприла виден суточный паттерн. Сверяемся с 24-ч амбулаторным мониторированием АД из клинических публикаций.

## 6. План файлов и функций

    src/
      pk_models.py
        - AbstractOralPK(ka, ke, Vd, F)
            .add_dose(t_h, dose_mg)
            .concentration(t_h) -> ng/mL
            .simulate(t_array) -> C_array
        - EnalaprilPK(AbstractOralPK):  sequential prodrug->enalaprilat
        - AzilsartanPK(AbstractOralPK): single compartment
        - AmlodipinePK(AbstractOralPK): single compartment
        Функции возвращают плазменную концентрацию активной формы в нг/мл.

      pd_models.py
        - hill_inhibition(C, Emax, IC50, n) -> fraction_0_to_1
        - apply_enalapril_effect(rr, C_ea)
            rr.setValue('Angiotensin__c_ACE', baseline * (1 - hill(...)))
        - apply_azilsartan_effect(rr, C_azi)
            rr.setValue('Angiotensin__c_AT1', baseline * (1 - hill(...)))
        - apply_amlodipine_effect(rr, C_aml)
            4 setValue: R_aa_0, R_ea_0, R_preglom_0, Y_ALVL0

      drug_simulator.py
        - DrugSimulator(sbml_path, pk_model, pd_applier, dose_schedule, dt_sim_s)
            .run(t_end_h) -> pandas.DataFrame(time, MAP, HR, CO, C_drug, ...)
            внутри: цикл с setValue + rr.simulate

      experiments/
        exp_01_pk_profile_check.py   # валидация уровня 1
        exp_02_steady_state_bp.py    # валидация уровня 2
        exp_03_enalapril_dose_response.py  # 5/10/20 мг сравнение
        exp_04_amlodipine_slow_accumulation.py  # 14-дневный ramp
        exp_05_azilsartan_monotherapy.py
        exp_06_combo_enalapril_amlodipine.py  # проверка аддитивности

      utils.py
        - load_baseline_params(sbml_path) -> dict (подхватывает значения из модели, чтобы не дублировать константы)
        - save_run(df, fig, name)

## Резюме принятых решений

1. Начальный подход — Python-обёртка поверх Tellurium, setValue каждые 10 секунд.
2. Четыре мишени для амлодипина, SBML ID зафиксированы: `R_aa_0, R_ea_0, R_preglom_0, Y_ALVL0`. Для микрососудов работаем с проводимостью, не сопротивлением.
3. Одна мишень для эналаприла (`c_ACE`), одна для азилсартана (`c_AT1`).
4. PK — полноценная 1-компартмент модель с дискретными дозами, эналаприл как prodrug -> active metabolite.
5. Валидация двухуровневая: PK-профиль отдельно, PD-ответ подключённым к CVS.
6. SBML-файл не редактируем — все модификации через runtime-API Tellurium.
