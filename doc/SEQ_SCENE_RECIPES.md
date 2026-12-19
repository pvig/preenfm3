# Recettes de Scènes SEQ — preenfm3

Guide de recettes musicales prêtes à l'emploi pour la page **`SEQ > Scene`** (`S1..S4`), exploitant la quantification globale, la transposition, le `Swing`, `Vel %`, `Speed`, les `Voice Roles`, le `Mute Mask` et l'**arpégiateur détaché**.

---

## Prérequis rapides

- **Arpégiateur dans les scènes** : dans `Menu > Config > Midi`, régler **`Arp in Preset = No`**.
  - Chaque `Hold B1..B4` capture alors `Root`, `Scale`, `Trp`, `Swing`, `Vel %`, `Speed`, `Mute Mask`, les 6 `Voice Roles` **et** les 7 paramètres d'arpégiateur des 6 timbres (`Clock`, `Dir`, `Oct`, `Pat`, `Div`, `Dur`, `Latch`).
  - L'horloge d'arpégiateur **`Ext`** suit automatiquement le tempo du séquenceur (ou du RK-008).
- **Transitions fluides** : `Hold B5` sur la page `Scene` pour choisir **`Sync: Bar`** (ou `Beat`).
- **Pilotage externe (RK-008)** : **`CC 114`** valeurs `0, 1, 2, 3` (`S1..S4`) en réception et en émission (avec `MIDI Send = CC`).
- **Pistes percussives** : passer **`Harm: Off`** dans `SEQ > Track` (`Enc 5`) sur les pistes de drums/percussions pour qu'elles gardent leur hauteur tout en suivant `Swing`, `Vel %` et `Speed`.

---

## Partie 1 — Ambiances debussiennes (Harmonie & Couleur modale)

*Astuce pour le motif de base* : enregistrer dans `SEQ > Step` un motif aéré (arpège lent en `C - D - G - A - E`, ou accords ouverts de quintes/neuvièmes).

### 1. *Reflets dans l'eau* — Médiantes chromatiques (`+4` / `+8` / `-3`)
Déplacer la tonique par **tierces** plutôt que par quintes crée cette sensation de flottement impressionniste.

| Scène | Root & Scale | Trp | Vel | Spd | Rôles / Mutes suggérés | Effet musical |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- |
| **S1** | `C PM` *(Penta Maj)* | `0` | `75%` | `x1` | T1 `Low`, T2 `High` | Clarté suspendue, sans demi-ton tendu |
| **S2** | `E Lyd` *(Lydien)* | `+4` | `95%` | `x1` | T1 `Even`, T2 `Odd`, T3 `Rise` | Glissement de tierce majeure, lumière irisée (`#4`) |
| **S3** | `Ab Lyd` *(Lydien)* | `+8` | `110%` | `x1` | T1 `Even`, T2 `Odd`, T3 `Rise` | Deuxième tierce majeure, climax flottant |
| **S4** | `A Dor` *(Dorien)* | `-3` | `60%` | `/2` | T1–T2 mutés, Pad seul | Retour feutré en demi-vitesse, couleur mélancolique |

---

### 2. *Pagodes / Estampes* — Pédale fixe (`Trp = 0`), seul le mode tourne
La hauteur brute ne change pas : la quantification ré-aimante le même motif dans un nouveau mode, comme un éclairage changeant sur un même paysage.

| Scène | Root & Scale | Trp | Vel | Spd | Effet musical |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **S1** | `D PM` | `0` | `80%` | `x1` | Pentatonique limpide, très aérien |
| **S2** | `D Dor` | `0` | `90%` | `x1` | Même tonique, bascule modale vers le dorien |
| **S3** | `G Lyd` | `0` | `105%` | `x1` | Notes ré-aimantées vers `C#` : ouverture lumineuse |
| **S4** | `B Pm` *(Penta Min)* | `0` | `65%` | `/2` | Épuration nocturne, très calme |

---

### 3. *L'Après-midi d'un faune* — Glissement par triton (`+6`) et ton entier
Évoque la gamme par tons debussyste tout en restant mélodiquement souple.

| Scène | Root & Scale | Trp | Vel | Spd | Effet musical |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **S1** | `C Lyd` | `0` | `70%` | `x1` | Chaleur pastorale, 4te augmentée `F#` |
| **S2** | `F# Lyd` | `+6` | `85%` | `x1` | Bascule au triton : dépaysement doux |
| **S3** | `G Mix` | `+7` | `100%` | `x1` | Tension fluide (7e mineure), sensation d'élan |
| **S4** | `Bb PM` | `-2` | `55%` | `/2` | Cadence suspendue par ton entier descendant |

---

### 4. *La Cathédrale engloutie* — Clair-obscur grave & solennel
Idéal avec des timbres FM d'orgue, de cloches et de chœurs, avec un léger `Swing` (`54–56%`).

| Scène | Root & Scale | Trp | Vel | Spd | Effet musical |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **S1** | `C Dor` | `-12` | `60%` | `/2` | Brume grave (octave basse), lent et résonant |
| **S2** | `C Lyd` | `0` | `115%` | `x1` | Montée d'octave et ouverture des harmoniques FM |
| **S3** | `Eb Maj` | `+3` | `125%` | `x1` | Tierce mineure au-dessus, massif et majestueux |
| **S4** | `C Phr` *(Phrygien)* | `-12` | `55%` | `/2` | Retour dans les profondeurs (`Db` phrygien) |

---

## Partie 2 — Recettes avec Arpégiateur détaché (`Arp in Preset = No`)

**Principe clé** : dans `SEQ > Step`, enregistrer simplement **des accords longs** (1 accord par mesure ou par demi-mesure, 3 à 4 notes). Les scènes activent, coupent et transforment les arpégiateurs des timbres qui partagent ce canal MIDI — **un seul accord séquencé devient tour à tour nappe, harpe, carillon ou pulse rythmique**.

### 5. *Jeux d'eau / Harpe impressionniste*
*Setup* : T1 = Pad doux, T2 = Harpe / Piano FM, T3 = Cloche cristalline (même canal MIDI).

| Scène | Harmonie | Vel | Spd | Arp T1 (Pad) | Arp T2 (Harpe) | Arp T3 (Cloche) | Rendu |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- | :--- |
| **S1** | `C PM` `0` | `70%` | `x1` | `Off` | `Off` *(muté)* | `Off` *(muté)* | Accords tenus calmes, brume initiale |
| **S2** | `C Lyd` `0` | `90%` | `x1` | `Off` | `Ext`, `Up`, `Oct 2`, `1/16`, `Dur 80%` | `Off` *(muté)* | La harpe s'éveille en vagues ascendantes |
| **S3** | `E Lyd` `+4` | `115%` | `x1` | `Off` | `Ext`, `Up&Dn`, `Oct 2`, `1/16` | `Ext`, `Rand`, `Oct 3`, `1/8`, `Dur 60%` | Scintillement complet harpe + gouttes cristallines |
| **S4** | `A Dor` `-3` | `55%` | `/2` | `Off` | `Ext`, `Down`, `Oct 1`, `1/8` | `Off` | Décrue descendante en demi-vitesse |

---

### 6. *Carillon polyrythmique* — Divisions d'arpégiateur déphasées
*Setup* : T1 = Marimba/Cloche grave, T2 = Célesta FM, T3 = Cloche aiguë (tous en `Arp = Ext`).

| Scène | Harmonie | Swg | Vel | Arp T1 | Arp T2 | Arp T3 | Rendu |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- | :--- |
| **S1** | `D PM` `0` | `50%` | `75%` | `Off` | `Ext`, `Up`, `1/8`, `Oct 1` | `Off` *(muté)* | Pulsation simple et méditative |
| **S2** | `D Dor` `0` | `50%` | `90%` | `Ext`, `Up`, `1/8`, `Oct 1` | `Ext`, `Down`, `1/12` *(triolet)*, `Oct 2` | `Off` | Polyrythmie binaire / ternaire hypnotique |
| **S3** | `F Lyd` `+3` | `50%` | `120%` | `Ext`, `Up&Dn`, `1/8` | `Ext`, `Up`, `1/16`, `Oct 2` | `Ext`, `Rand`, `1/12`, `Oct 3` | Carillon dense et lumineux |
| **S4** | `A Pm` `-5` | `50%` | `50%` | *(muté)* | `Ext`, `Down`, `1/8`, `Dur 40%` | `Ext`, `Down`, `1/4`, `Oct 2` | Écho lointain, raréfaction des attaques |

---

### 7. *Minimalisme FM (façon Steve Reich / Brian Eno)*
*Setup* : T1 & T2 = 2 timbres FM proches (ex. Rhodes + Pluck doux), avec **`Voice Role`** en `Even` / `Odd` sur `S2..S3`.

| Scène | Harmonie | Swg | Vel | Spd | Rôles T1 / T2 | Arp T1 & T2 | Rendu |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| **S1** | `C PM` `0` | `50%` | `80%` | `x1` | `All` / `All` | T1 `Ext 1/8 Up`, T2 `Off` | Motif mécanique épuré |
| **S2** | `C PM` `0` | `54%` | `95%` | `x1` | `Even` / `Odd` | T1 `Ext 1/16 Up Pat 1`, T2 `Ext 1/16 Up Pat 2` | Ping-pong stéréo avec motifs complémentaires |
| **S3** | `G Lyd` `+7` | `58%` | `115%` | `x1` | `Even` / `Odd` | T1 `Ext 1/16 Up&Dn Oct 2`, T2 `Ext 1/16 Rand Oct 2` | Élargissement harmonique et rythmique |
| **S4** | `C Dor` `0` | `50%` | `60%` | `/2` | `Low` / `High` | T1 `Off`, T2 `Ext 1/8 Down` | Retour posé, séparation grave / aigu |

---

### 8. *Morphing Pad ↔ Pulse* (idéal pour séquencer `CC 114` sur le RK-008)
*Setup* : 1 accord par mesure dans le SEQ. T1 = Basse FM, T2 = Pad/Strings, T3 = Lead/Pluck.

| Scène (`CC 114`) | Harmonie | Vel | Rôles / Mutes | Arp T1 (Basse) | Arp T2 (Pad) | Arp T3 (Pluck) | Rôle dans le morceau |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :--- |
| **S1 (`val 0`)** | `C Min` `0` | `70%` | T1 `Low`, T2 `All`, T3 muté | `Off` | `Off` | `Off` | **Intro** — basse tenue + pad large |
| **S2 (`val 1`)** | `C Min` `0` | `95%` | T1 `Low`, T2 `All`, T3 muté | `Ext`, `Up`, `1/16`, `Oct 1`, `Pat` syncopé | `Off` | `Off` | **Couplet** — la basse s'anime en pulse 1/16 |
| **S3 (`val 2`)** | `Ab Lyd` `+8` | `130%` | T1 `Low`, T2 `Mid`, T3 `Rise` | `Ext`, `Up`, `1/16`, `Oct 2` | `Off` | `Ext`, `Up&Dn`, `1/16`, `Oct 2` | **Drop / Refrain** — ouverture FM max + double arp |
| **S4 (`val 3`)** | `G Phr` `+7` | `60%` | T1 muté, T2 `All`, T3 `Fall` | `Off` | `Off` | `Ext`, `Down`, `1/8`, `Dur 90%` | **Break** — coupure basse, tension phrygienne |

---

## Conseils FM & Live

- **Vélocité → Timbre FM** : dans la matrice de modulation de tes patches, routage `Vel → IM1 / IM2` (index de modulation). Passer de `Vel 60%` (`S4`) à `Vel 125%` (`S3`) ouvrira naturellement le spectre comme un filtre passe-bas analogique.
- **Durée d'arpégiateur (`Dur`)** : baisser `Dur` à `30–45%` sur une scène crée un staccato très sec sans toucher aux enveloppes du patch ; la remonter à `90–100%` donne un jeu legato/harpe.
- **Enregistrement sur RK-008** : arme une piste sur le RK-008, joue tes scènes sur `B1..B4` (le preenfm3 émet `CC 114` valeurs `0..3`), puis relis la piste du RK-008 pour rejouer toute la structure harmonique et arpégée automatiquement.
