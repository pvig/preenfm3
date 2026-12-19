# SEQ — Matrice d'Actions Normalisée

Document de référence des actions du séquenceur PreenFM3 (boutons courts, appuis longs, boutons matériels, encodeurs), normalisé selon 4 principes :
1. **Continuité / symétrie de navigation** : un bouton qui mène à une page permet, à l'arrivée, soit de continuer vers une sous-page, soit de revenir à la précédente (jamais d'effacement surprise).
2. **Ancres fixes** : `B1` = retour parent/racine sur **tous** les sous-écrans (hors grille `Mute 1..6`), `B6` = `Play/Stop`, `SEQ` (matériel) = remonter d'un niveau.
3. **Unification `Step` / `CC`** : `B4 = Rec` et `B5 = Clr` (`Hold B5 = ClrAll`) sur les deux écrans d'enregistrement.
4. **Sécurité des appuis longs (`Hold`)** : aucun `Hold` destructif sur les boutons de navigation, `Mute`, `Rec` ou dans `Mute 1..6`.

---

## 1. Arborescence des écrans

```mermaid
flowchart TD
    Perf["Perf (Lvl 0 · DARK_YELLOW)"]
    Scene["Scene (Lvl 1 · YELLOW / CYAN)"]
    Mute6["Mute 1..6 (Lvl 1 · GREEN)"]
    Step["Step (Lvl 0 · DARK_YELLOW / RED)"]
    Sub["Sub 1..6 (Lvl 1 · ORANGE)"]
    Edit["Step Edit (Lvl 1 YELLOW / Lvl 2 WHITE)"]
    Track["Track (Lvl 1 · YELLOW)"]
    CC["CC (Lvl 0 · DARK_YELLOW / RED)"]

    Perf -- "B1" --> Scene
    Perf -- "Hold B1" --> Mute6
    Perf -- "B2" --> Step
    Perf -- "Hold B2" --> Track
    Perf -- "B3" --> CC

    Scene -- "B1 / SEQ / MENU" --> Perf
    Mute6 -- "Hold B1 / SEQ / MENU" --> Perf

    Step -- "B2 / SEQ" --> Perf
    Step -- "B1 (note)" --> Edit
    Step -- "B1 (hyperstep) / Hold B1" --> Sub
    Step -- "B3" --> Track

    Sub -- "B1 / SEQ" --> Step
    Sub -- "B2" --> Edit

    Edit -- "B1 / SEQ" --> Step

    Track -- "B1 / Hold B2 / SEQ" --> Perf
    Track -- "B2" --> Step
    Track -- "B3" --> CC

    CC -- "B1 / B3 / SEQ" --> Perf
    CC -- "B2" --> Step
```

---

## 2. Matrice des boutons — Appui court

| Écran | Niv. / Bordure | `B1` | `B2` | `B3` | `B4` | `B5` | `B6` | `SEQ` (hw) | `MENU` (hw) |
|---|---|---|---|---|---|---|---|---|---|
| **Perf** | 0 · `DARK_YELLOW` | `Scene` → Scene | `Step` → Step | `CC` → CC | `Mute` *(piste)* | **`ReSync`** *(piste)* | `Play/Stop` | *(rien)* | Menu SEQ *(Load/Save)* |
| **Track** | 1 · `YELLOW` | `Perf` → Perf | `Step` → Step | `CC` → CC | `Mute` *(piste)* | **`ReSync`** *(piste)* | `Play/Stop` | → Perf | Menu SEQ |
| **Step** | 0 · `DARK_YELLOW` *(RED Rec)* | `Edit` / `Sub>` | **`Perf`** → Perf | `Track` → Track | **`Rec`** *(Live Step)* | **`ClrSt`** *(pas)* | `Play/Stop` | → Perf | Menu SEQ |
| **Sub 1..6** | 1 · `ORANGE` | `Back` → Step | `Edit` → Edit | — | `Mute` *(piste)* | **`ClrSt`** *(pas)* | `Play/Stop` | → Step | Menu SEQ |
| **Step Edit** | 1 · `YELLOW` *(2 · `WHITE`)* | `Back` → grille | `Step+` *(pas suiv.)* | — | `Mute` *(piste)* | **`ClrSt`** *(pas)* | `Play/Stop` | → grille | Menu SEQ |
| **CC** | 0 · `DARK_YELLOW` *(RED Rec)* | `Perf` → Perf | `Step` → Step | **`Perf`** → Perf | **`RecCC`** *(CC piste)* | **`ClrCC`** *(couche)* | `Play/Stop` | → Perf | Menu SEQ |
| **Scene** | 1 · `YELLOW` *(CYAN pend)* | **`Back`** → Perf | `S1` *(recall)* | `S2` *(recall)* | `S3` *(recall)* | `S4` *(recall)* | `Play/Stop` | → Perf | → Perf |
| **Mute 1..6** | 1 · `GREEN` | `M1` | `M2` | `M3` | `M4` | `M5` | `M6` | → Perf | → Perf |

---

## 3. Matrice des appuis longs (`Hold`) & combos

| Écran | `Hold B1` | `Hold B2` | `Hold B3` | `Hold B4` | `Hold B5` | `Hold B6` | Combo 2 boutons |
|---|---|---|---|---|---|---|---|
| **Perf** | → `Mute 1..6` | → `Track` | — | — | **`Bar ReSync`** *(cyan)* | `Stop + Rew + Panic` | — |
| **Track** | → `Mute 1..6` | → `Perf` | — | — | **`Bar ReSync`** *(cyan)* | `Stop + Rew + Panic` | — |
| **Step** | → `SUB 1` | — | — | — | **`ClrAll`** *(pattern)* | `Stop + Rew + Panic` | `B1+Enc` Note · `B5+Enc` Vel |
| **Sub 1..6** | `SUB +1` *(1..6)* | — | — | — | **`ClrAll`** *(Sub)* | `Stop + Rew + Panic` | — |
| **Step Edit** | → `Mute 1..6` | — | — | — | **`ClrAll`** *(pattern)* | `Stop + Rew + Panic` | — |
| **CC** | → `Mute 1..6` | — | — | — | **`ClrAllCC`** *(piste)* | `Stop + Rew + Panic` | — |
| **Scene** | `Sync` *(Imm/Beat/Bar)* | `Save S1` | `Save S2` | `Save S3` | `Save S4` | `Stop + Rew + Panic` | `Hold Sx + Tap Sy` = Copy |
| **Mute 1..6** | → `Perf` | — | — | — | — | — | — |

---

## 4. Matrice des encodeurs (`E1..E6`)

| Écran | `E1` | `E2` | `E3` | `E4` | `E5` | `E6` |
|---|---|---|---|---|---|---|
| **Perf** | `Clock` *(Int/Ext)* | `BPM` | `G.Trp` *(-24..+24)* | `Root` *(C..B)* | `Scale` *(Off..PM)* | `Swing` *(50..75%)* |
| **Track** | `NLen` *(1..64)* | `NDiv` *(/1../32)* | `KTrp` *(On/Off)* | `CCLen` *(Sync, 1..64)* | `Harm` *(On/Off)* | `Scn` *(On/Off)* |
| **Step / Sub** | `Cursor` | `StepSize` *(1..64)* | *(libre)* | `Note` *(ou Sub1..6)* | `Velocity` *(ou SubTrp)* | `NLen` *(1..64)* |
| **Step Edit** | `Note 1` | `Note 2` | `Note 3` | `Note 4` | `Note 5` | `Velocity` |
| **CC** | `NLen` *(1..64)* | `CCLen` *(Sync, 1..64)* | `Layer` *(0..5)* | `NDiv` *(/1../32)* | `CCDiv` *(Sync, /1../32)* | `V-Role / V-Rule` |
| **Scene** | `Vel %` *(25..150%)* | `Speed` *(/32..x2)* | `G.Trp` *(-24..+24)* | `Root` *(C..B)* | `Scale` *(Off..PM)* | `Swing` *(50..75%)* |
