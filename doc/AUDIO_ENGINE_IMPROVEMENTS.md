# Améliorations du moteur audio (Optimisations CPU, Anti-Aliasing & Voice Engine)

Ce document récapitule l'ensemble des optimisations CPU, corrections de bugs DSP, techniques d'anti-aliasing sans oversampling (0 octet de RAM `DTCMRAM` supplémentaire), refonte du moteur de gestion des voix et enrichissements de l'arpégiateur appliqués au moteur de synthèse du **preenfm3**.

---

## 1. Anti-Aliasing sans Oversampling (0 RAM supplémentaire)

Le STM32H7 disposant d'un budget `DTCMRAM` contraint (128 Ko) et d'un budget CPU serré à 16 voix × 6 opérateurs FM, l'aliasing a été traité à la source mathématique de chaque étage non-linéaire plutôt que par suréchantillonnage global.

### 1.1 Interpolation linéaire généralisée des tables d'ondes (`Osc.h`)
- **Problème initial** : En mode standard, les lectures de tables d'ondes utilisaient une troncature entière (`wave[(int)phase & max]`). Ce maintien d'ordre zéro (escalier) injectait un bruit de quantification de phase autour de -48 dB, qui était ensuite **amplifié et démultiplié par les indices de modulation FM (`IM`)** lorsque l'oscillateur servait de modulateur.
- **Solution** :
  - Ajout des helpers inlinés `Osc::sampleLinear()` et `Osc::sampleLinearPositive()` dans `firmware/Src/synth/Osc.h`.
  - Remplacement de toutes les lectures tronquées dans `getNextBlock()`, `getNextBlockHQ()`, `getNextBlockWithFeedback()` et `getNextBlockWithFeedbackAndEnveloppe()`.
  - Le plancher de bruit des modulateurs et porteurs passe de ~-48 dB à **~-96 dB**, éliminant la rugosité numérique dans l'aigu en FM profonde.
  - Les tables dans `Osc.cpp` possédant déjà l'échantillon de garde `wave[size] = wave[0]`, l'interpolation `(1 - frac) * s0 + frac * s1` ne nécessite qu'un seul masquage binaire et deux FMA matériels (`vfma.f32`).

### 1.2 Déformation de phase continue pour le Wave Warp (`Osc.h`)
- **Problème initial** : `applyWarpSample()` quantifiait la phase en entier `0..max` avant d'appliquer les opérations de symétrie/pliage (`warpPhaseIndex`), brisant toute continuité sous-échantillon même lorsque l'interpolation HQ était activée.
- **Solution** :
  - Introduction de `Osc::sampleWarpedLinear()` dans `firmware/Src/synth/Osc.h`, qui déforme la phase flottante continue `phasePos` sur `[0, max + 1)` (dead-zone, pliage triangulaire, miroir, etc.) **avant** de séparer partie entière et partie fractionnaire pour interpoler linéairement dans la table.

### 1.3 Feedback FM à phase fractionnaire et filtre de Hunt dans la boucle (`Osc.h`)
- **Problème initial** : Dans `Osc::getNextBlockWithFeedbackAndEnveloppe()`, l'indice de lecture incluait la rétroaction sous forme entière (`intIndex = (int)(fIndex + feedback)`), et le filtre passe-bas à 2 pôles n'était appliqué qu'à la sortie audio, **en dehors** de la boucle de rétroaction. La boucle de feedback rebouclait donc un signal non filtré à phase quantifiée, provoquant un départ rapide en chaos/bruit blanc dès que le feedback montait.
- **Solution** :
  - Lecture interpolée en phase continue `sampleLinearPositive(oscState->Index + feedback)` à l'intérieur de la boucle.
  - Réinjection de l'échantillon filtré (filtre de Hunt `0.5 * (y[n] + y[n-1])`, qui possède un zéro exact à Nyquist) dans l'état de rétroaction.

### 1.4 ADAA du 1er ordre (Antiderivative Anti-Aliasing) sur les Wavefolders et Saturateurs (`VoiceFx.cpp`, `Voice.cpp`)
- **Problème initial** : Les non-linéarités fortes de `Voice::fxAfterBlock()` (`fold`, `tanh4`, `sat25`, `sigmoid`, `wrap`) repliaient directement les harmoniques au-delà de Nyquist dans le spectre audible, particulièrement sur `FILTER_FOLD`, `FILTER_LPXOR`, `FILTER_LPXOR2`, `FILTER_18DB`, `FILTER_LADDER2`, `FILTER_TEEBEE`, `FILTER_PKF`, `FILTER_SVFLH`, `FILTER_WRAP` et `FILTER_SAT`.
- **Solution** : Calcul analytique de la moyenne continue de la non-linéarité $f(x)$ entre deux échantillons successifs $[x_{n-1}, x_n]$ via sa primitive $F(x) = \int f(x)\,dx$ :
  $$\text{ADAA}_1(x_n, x_{n-1}) = \frac{F(x_n) - F(x_{n-1})}{x_n - x_{n-1}}$$
  avec repli automatique sur le point milieu $f\!\left(\frac{x_n + x_{n-1}}{2}\right)$ lorsque $|x_n - x_{n-1}| \le \epsilon$.
  - **`foldADAA(x4)`** : Pour $\text{fold}(x_4) = |d| - 0.25$ avec $d = (x_4 + 0.25) - \text{roundf}(x_4 + 0.25) \in [-0.5, 0.5]$, la primitive analytique :
    $$F_{\text{fold}}(x_4) = d \cdot (0.5\,|d| - 0.25)$$
    s'annule aux bornes $d = \pm 0.5$ ($F(\pm 0.5) = 0$). Elle est donc **$C^1$-continue sur tout $\mathbb{R}$** à travers un nombre arbitraire de repliements sans avoir besoin de suivre l'indice de période entière.
  - **`tanh4ADAA(x)`** : Pour $\text{tanh4}(x) = \frac{x}{\sqrt{x^2 + 1}}$, la primitive exacte est :
    $$F_{\text{tanh4}}(x) = \sqrt{x^2 + 1}$$
    évaluée en une seule instruction FPU matérielle `vsqrt.f32` (`sqrtf(x * x + 1.0f)`), parfaitement lisse (contrairement à l'approximation par manipulation de bits `sqrt3` qui créait des cassures de pente).
  - **`sat25ADAA(x)`** : Primitive continue $F_{\text{sat25}}(x) = x^2\left(0.5 - \frac{1}{12}|x|\right)$ sur $|x| \le 4$ et constante $\frac{8}{3}$ au-delà.
  - **`sigmoidADAA(x)`** : Primitive polynomiale $C^1$ clampée $F_{\text{sigmoid}}(x) = x^2(0.75 - 0.125\,x^2) + (|x| - |x_c|)$.
  - **`wrapADAA(x)`** : Symétrie centrée en zéro $u = 0.5x + 0.5$, $d = u - \lfloor u \rfloor$, primitive $F_{\text{wrap}}(x) = 2d(d - 1)$.
  - **Empreinte mémoire nulle** : Seul l'échantillon précédent `prevX` est sauvegardé entre les blocs dans les variables d'état (`v1L..v8R`) propres à chaque voix, et `prevF = F(prevX)` est initialisé une seule fois en début de bloc de 32 échantillons puis chaîné (`prevF = f`) dans la boucle.

### 1.5 Mipmapping fréquentiel des tables d'ondes riches (`Osc.cpp`, `Osc.h`)
- **Problème initial** : Les formes d'ondes riches intégrées (`SAW`, `SQUARE`, `S_Q4`, `SIN_ZERO`, `SIN_POS`) contiennent jusqu'à 20 harmoniques dans `waves.c`. Au-delà de $f > 1200\text{ Hz}$ ($20 \times 1200\text{ Hz} = 24000\text{ Hz}$, fréquence de Nyquist à $48\text{ kHz}$), les harmoniques supérieures dépassaient Nyquist et se repliaient dans le spectre audible, phénomène encore amplifié lorsque ces formes d'ondes servaient de modulateurs FM.
- **Remplacement de `sin_square` par `s_q4` (TX81Z W4)** : L'ancienne table `sin_square` était redondante (simple sinus d'octave $2\times f$). Elle est remplacée par la forme d'onde légendaire `s_q4` du Yamaha TX81Z ($f(t) = \sin(2t)$ sur $[0, \pi]$, $0$ sur $[\pi, 2\pi]$), générée par décomposition de Fourier à 20 harmoniques (bandlimited), à offset DC nul, et dotée de 4 niveaux de Mipmaps anti-aliasing complets.
- **Solution** :
  - Génération unique au démarrage (`Osc::init()` via `buildShapeMipmaps()`) de 4 sous-tables limitées en bande par forme d'onde directement par projection/reconstruction de Fourier exacte sur `sinTable` (sans appel `sinf`/`cosf`, en moins de $0.5\text{ ms}$ au boot) :
    - **Niveau 0 (table de base, 20 harmoniques)** : $f \le 1200\text{ Hz}$
    - **Niveau 1 (10 harmoniques max)** : $1200\text{ Hz} < f \le 2400\text{ Hz}$
    - **Niveau 2 (5 harmoniques max)** : $2400\text{ Hz} < f \le 4800\text{ Hz}$
    - **Niveau 3 (2 ou 3 harmoniques max)** : $4800\text{ Hz} < f \le 9600\text{ Hz}$
    - **Niveau 4 (fondamentale $h = 1$ uniquement)** : $f > 9600\text{ Hz}$
  - **0 octet de `DTCMRAM` utilisé** : Les sous-tables sont réparties dans les régions mémoire libres hors `DTCMRAM` (`.ram_d1`, `.ram_d2b`, `.ram_d3`, `.instruction_ram`).
  - **0 surcoût CPU dans la boucle audio** : Toutes les sous-tables d'une même forme d'onde conservant exactement la même taille `max` (`2048` ou `1024`), la sélection du pointeur `wave = getWaveTableMipmap(shape, oscState->frequency)` s'effectue **une seule fois par bloc de 32 échantillons** avant la boucle, sans jamais altérer la continuité de phase `oscState->index` lors des glissandos ou pitch-bends.

### 1.6 Oversampling 2x ciblé en registres en mode `HQ` (96 kHz -> 48 kHz, 0 octet de RAM) (`Osc.h`)
- **Problème initial** : Lorsque les indices de modulation FM (`IM`) ou le feedback sont très élevés, la fréquence instantanée des opérateurs modulés varie très vite et génère des bandes latérales FM dépassant $24\text{ kHz}$. Doubler la taille des buffers de blocs en RAM aurait coûté de la `DTCMRAM` et doublé le coût des filtres en aval.
- **Solution** : En mode **`HQ`** (`FM_DECIMATION_HQ`, `waveInterpolationEnabled != 0`), suréchantillonnage 2x ($96\text{ kHz}$) **directement dans les registres FPU** avec pas de phase divisé par 2 (`0.5f * phaseIncrement` / `0.5f * freq`), laissant **0 % de surcoût d'oversampling** au mode `Full` par défaut :
  - **Opérateurs FM modulés et porteurs (`Osc::getNextSample()`)** : En mode `HQ`, évaluation de deux sous-échantillons à $96\text{ kHz}$ (`midValue` à $t - T/2$ et `currentValue` à $t$) suivie d'un filtre FIR demi-bande à phase linéaire 3 points en cosinus surélevé `[0.25, 0.5, 0.25]` (`0.5f * midValue + 0.25f * (prevValue + currentValue)`, double zéro à $48\text{ kHz}$) réutilisant `oscState->waveDecimationHeldSample`.
  - **Opérateurs avec Feedback FM (`Osc::getNextBlockWithFeedbackAndEnveloppe()`)** : En mode `HQ`, la boucle d'auto-modulation tourne à **$96\text{ kHz}$** (2 sous-étapes par échantillon avec mise à jour intermédiaire `midLast0` du feedback et décimation 3 points `[0.25, 0.5, 0.25]`), doublant la plage de stabilité du feedback avant décrochage chaotique.
  - **Rendu de bloc `HQ` (`Osc::getNextBlockHQ()`)** : Applique également le suréchantillonnage 2x à $96\text{ kHz}$ avec décimation 3 points `[0.25, 0.5, 0.25]`.

### 1.7 Suppression de l'Aliasing de Modulation sur les Filtres (`VoiceFx.cpp`)
- **Problème initial** : Les non-linéarités utilisant la table sinus (`satSin`) appliquaient une conversion entière directe d'indice (`uint_fast16_t pos`), produisant des marches d'escalier audibles et un bruit de zipper lorsque les filtres étaient modulés par des LFOs rapides ou des enveloppes vives.
- **Solution** :
  - Interpolation linéaire sous-échantillon continue sur `sinTable` dans `satSin(float x, float drive, float posF)`.
  - Bornage analytique des saturations sigmoïdes pour éviter les repliements spectraux brusques lors des excursions extrêmes de modulation.

---

## 2. Optimisations CPU, Filtres DSP et Gestion des Voix

### 2.1 Filtres DSP Avancés (`VoiceFx.cpp`)
1. **Émulation TB-303 avec scaling de Padé (2,2) (`FILTER_TEEBEE`)** :
   - Remplacement de l'approximation grossière `expf_fast` par un approximant de Padé (2,2) avec mise à l'échelle et élévation au carré (`exp_pole(float p)`). Cette formulation garantit exactement $1.0000000$ à $p = 0$, éliminant toute instabilité numérique et garantissant une tenue de résonance parfaite près du cercle unité dans le plan z pour l'échelle à diodes 4 pôles.
   - Restitution du comportement dynamique authentique du condensateur d'accent C13 ("gummy capacitor") de la Roland TB-303, déclenché directement dès que la vélocité MIDI brute atteint $\ge 78$ (indépendamment de l'atténuation d'échelle `engine1.velocity` du PreenFM3).
2. **Refonte de `Ap4D` : True Dual Nested Allpass Phaser** :
   - Transformation du filtre `FILTER_AP4D` en un véritable phaser à 4 étages allpass imbriqués (*Nested Allpass*) avec diffusion stéréo découplée.
   - Les paramètres 1 (`Freq`) et 2 (`Depth / Spread`) modulent les 4 fréquences de coupure réparties pour créer des encoches de phase profondes et spatialisées sans déphasage mono destructeur.
3. **Refonte de `FILTER_ORYX`** :
   - Rééquilibrage complet des gains internes de la structure SVF, stabilisation des coefficients de rétroaction non-linéaire (`fb` et `fb2`) et réduction du bruit de dérive analogique.

### 2.2 `Voice.cpp` & `Voice.h`
1. **Correction du cache `targetFreqHarm` (gain majeur en FPU double précision)** :
   - `targetFreqHarm` était initialisé à `1.0f` alors que `newTargetFreqHarm` vaut `0.0f` par défaut lorsque le décalage harmonique (`harm`) n'est pas modulé.
   - À cause de ce décalage initial et du fait que `targetFreqHarm` n'était jamais mis à jour dans la branche `else`, la condition `newTargetFreqHarm != targetFreqHarm` restait vraie sur **100 % des blocs**, exécutant à chaque bloc une exponentielle **double précision logicielle** (`pow(2.0, ...)` — plusieurs centaines de cycles sur Cortex-M7 dont la FPU est simple précision uniquement).
   - **Correctif** : Initialisation de `targetFreqHarm = 0.0f`, mise à jour systématique du cache dans les deux branches, et remplacement de `pow(2.0, ...)` par `powf(2.0f, ...)`.
2. **Cache `lastDecimationMode_` dans `updateWaveDecimationMode()`** :
   - Évite de recalculer `1u << bits`, la division `1.0f / scale` et 30 écritures dans `oscState1_..6_` à chaque bloc lorsque le mode de décimation n'a pas changé.
3. **Limitation de `updateWarpWithMatrix()` aux oscillateurs actifs de l'algorithme** :
   - Au lieu de mettre à jour systématiquement les 6 oscillateurs, la boucle s'arrête à `algoInformation[algo].osc` (ex. 3 ou 4 opérateurs sur les algorithmes 1 à 11).
4. **Suppression des appels `roundf()` inutiles dans `FILTER_XOR`** :
   - Le cast `(int)` sur `FLOAT2SHORT * (*sp)` effectue déjà la troncature entière en 1 cycle (`vcvt.s32.f32`), rendant les 64 appels `roundf()` par bloc superflus.
5. **Constantes flottantes simple précision (`f`)** :
   - Remplacement des littéraux `double` (`0.9`, `0.2`, `0.02`, `5.22617147`) dans `Voice.cpp` qui forçaient des promotions `float -> double -> float` en émulation logicielle.
6. **Court-circuit de `FILTER_OFF` à gain unitaire** :
   - Lorsque `mixerGain` est à `1.0f` (`0.9999f < mixerGain < 1.0001f`), la boucle de 64 multiplications sur `sampleBlock` est évitée.
7. **Factorisation dans `FILTER_LP`, `FILTER_HP`, `FILTER_BASS`, `FILTER_BP` et `FILTER_SVFLH`** :
   - Mise en registres locaux des états des filtres et suppression des appels redondants à `sqrt3(f)` et `cosf(theta)`.
8. **Maintien des DC Blockers sur les 22 cascades FM modulantes** :
   - Les filtres `freqN = fNx - fNxm1 + 0.99525f * freqN` sont strictement préservés sur les modulateurs intermédiaires afin d'éviter tout décalage en composante continue (offset DC) susceptible de désaccorder les porteuses (pitch drift parasite).

### 2.3 `Osc.cpp` & `Osc.h`
1. **Correction des `break` manquants dans `Osc::getNoteRealFrequencyEstimation()`** :
   - Les `case OSC_FT_KEYB:` et `case OSC_FT_KEYB2:` n'avaient pas de `break;` et tombaient par erreur dans `case OSC_FT_FIXE:`, faussant l'estimation de fréquence réelle des notes.
2. **Inlining et FMA de `Osc::glideStep()`** :
   - Déplacement de `glideStep()` dans `Osc.h` et remplacement de `(freq * (1.0f - phase)) + nextFreq * phase` par `freq + (nextFreq - freq) * phase` (1 FMA au lieu de 3 opérations).
3. **Réduction de phase `fIndex` hors de la boucle de 32 échantillons** :
   - Dans toutes les variantes de `getNextBlock*()`, le masque binaire `& max` gère nativement le débordement d'indice dans la boucle interne. Le `while (fIndex >= max)` a donc été sorti de la boucle de 32 échantillons pour n'être exécuté qu'une seule fois en fin de bloc.
4. **Factorisation des branches `waveDecimationEnabled` / `waveInterpolationEnabled`** :
   - Le test de décimation est désormais évalué une seule fois par bloc de 32 échantillons au lieu d'être testé à chaque échantillon dans les boucles FM.

### 2.4 Gestion des Voix, Anti-Click et Cycle de Vie (`Timbre.cpp`, `Synth.cpp`, `voice_allocator.h`)
1. **Rampe de fade-out anti-click lors de la réduction de voix (`stepZeroFade`)** :
   - Auparavant, réduire le nombre de voix allouées à un timbre (par exemple de 3 à 2 voix, ou de 1 à 0 voix) coupait brutalement les voix retirées au milieu d'un cycle audio, produisant un clic numérique très désagréable.
   - Implémentation de `addRemovalFade()` et `stepZeroFade()` : les voix en cours de retrait bénéficient d'un fondu de sortie linéaire sur 4 blocs de calcul (128 échantillons, soit ~2.7 ms à 48 kHz). Ce micro-fondu garantit une transition totalement inaudible et continue vers le niveau zéro sans aucune discontinuité d'amplitude.
2. **Correction du drone continu à 0 voix dans le bus de mixage (`Synth.cpp`)** :
   - Lorsqu'un timbre voyait son nombre de voix passer à 0, `Timbre::getNextSampleBlock()` cessait d'actualiser son buffer interne `sampleBlock_`. Cependant, `Synth::buildNewSampleBlock()` continuait de mixer ce dernier buffer figé dans la sortie générale, générant une tonalité parasite continue à ~1500 Hz (fréquence de bloc).
   - Le buffer de mixage du timbre est désormais mis à zéro dès que la polyphonie tombe à 0 ou que le timbre est silencieux, éliminant tout résidu audio.
3. **Suppression des coupures de voix artificielles (`checkSilenceTail`, `purgeOldestReleasedVoice`)** :
   - Suppression intégrale des routines heuristiques qui tentaient de forcer l'extinction des voix sur la base de seuils d'énergie arbitraires.
   - Le cycle de vie des voix repose désormais de manière 100% fiable sur l'extinction naturelle des enveloppes de porteuse (`carrierEnv->isFinished()`) et la politique LRU robuste de `VoiceAllocator` (Ambika).
4. **Sécurisation du passage à 0 voix avec arpégiateur / ratchet actif** :
   - Corrige un hard fault survenu lorsque l'utilisateur mettait les voix à zéro alors qu'un ratchet d'arpège était en cours : `stopArpRatchet()` n'essaie plus d'envoyer un Note Off sur des indices de voix invalidés (`voiceNumber_ == -1`).
5. **Protection automatique de la basse au vol de voix (*Bass-Protect Voice Stealing*) (`voice_allocator.h`)** :
   - En cas de saturation de polyphonie (`size_ > 1`), l'allocateur identifie la note active la plus basse (`lowest active note`) et la sanctuarise : il ne vole que la note la plus ancienne parmi les notes d'accords et de mélodie supérieures, assurant une assise harmonique inébranlable sous les doigts.
6. **Restauration sans vol de voix (`restoreHeldNotes`)** :
   - Lors du relâchement d'une note en polyphonie lorsque le nombre de touches maintenues dépasse le nombre de voix du timbre, seules les `N` notes les plus hautes (priorité `HIGH_NOTE`) sont éligibles et ne sont relancées que sur une voix réellement libre ou relâchée.

### 2.5 Effets par Timbre (`TimbreFx.cpp`)
1. **`delayInterpolation()` / `delayInterpolation2()`** : suppression de `floorf()` (remplacé par `(float)(int)readPos`, identique pour `readPos >= 0`) et masquage des **deux** index par `& bufferLenM1` — corrige un accès hors buffer possible.
2. **Court-circuit `FILTER2_OFF`** : `fxAfterBlock()` sort immédiatement, sans recalculer la matrice de modulation d'une voix éteinte ni lire les destinations.
3. **`PINGPONG`** : les coefficients des HP / LP de feedback (polynômes cubiques), utilisés uniquement à SR/4, ne sont plus recalculés qu'une fois sur 4 échantillons.
4. **`GRAIN1` / `GRAIN2`** : `fabs()` (double) → `fabsf()` (instruction `VABS.F32`).
5. **`STEREO_BP`** :
   - Le HP d'entrée `hb6`/`hb8` était exécuté deux fois sur le même état (copier-coller). La 2e passe valant exactement `y = b1 · y_pass1`, elle est fusionnée en une seule passe aux coefficients équivalents (`a0' = b1·a0`, `b1' = b1²`) : **même son, moitié du calcul**.
   - Le hold du limiteur (`holdSamples`, 30 ms) est persistant (stocké dans `hb4_y1`, inutilisé par cet effet → 0 octet de RAM en plus) et ne bloque que le relâchement.
   - `wetL/wetR * makeup` pré-calculés hors boucle.
6. **`DIFFUSER`** : les 5 longueurs de lecture allpass (constantes sur le bloc) sont converties une seule fois en offsets entiers (`ceilf`), et les `modulo(float)` sur les index d'écriture entiers sont remplacés par un simple test entier.
7. **Registres locaux / `__restrict__`** : `FLANGE`, `CHORUS`, `DIMENSION`, `DOUBLER`, `TRIPLER` copient leurs états de filtres dans des variables locales pendant la boucle de 32 échantillons ; tous les autres effets utilisent des pointeurs `__restrict__` pour `sampleBlock_` et le buffer de delay.
8. Réinitialisation complète des états (`low3/4`, `band3/4`, `inputWritePos1..5`) au changement d'effet.

### 2.6 `FxBus.cpp` & `FxBus.h` (Réverbe Dattorro / Griesinger)
1. **Suppression de 160 appels `floorf()` par bloc de 32 échantillons** :
   - Remplacement par `FxBus::readSampleInt(int delay)` pour un adressage entier direct sur les lignes à retard à délais entiers constants (`predelay`, `input_AP1..4`, `tank_d1..d4`).
2. **Pré-combinaison algébrique des 2 filtres passe-bas 1 pôle en cascade du tank** :
   - Fusion en un unique filtre à 1 multiplication par état (`a0 * x + a1 * z1 + a2 * z2`).
3. **Protection mémoire sur `modulo2` et strict-aliasing sur `fastroot()`** :
   - `modulo2` est masqué systématiquement par `& 1023` avant l'indexation de `notefreq[]`.
   - `fastroot()` utilise une `union` conforme au standard C++ au lieu d'un cast de pointeur `int*`.
4. **Correction d'initialisation et d'ordre de calcul des paramètres de la réverbe** :
   - Initialisation de `lfo1tri..lfo4tri`, appel effectif à `paramChanged()` dans `FxBus::init()`, et calcul de `sizeParam` **avant** `lfoDepth`.

---

## 3. Saturation Analogique et Sommation Chaude (Warm Saturation)

Pour conférer du corps et une couleur analogique aux timbres sans aliasing numérique, un étage de saturation analogique douce et musicale a été introduit dans le moteur de synthèse.

### 3.1 Modèles de Saturation DSP et ADAA sans Branchement (`FxBus.cpp` & `FxBus.h`)
Les algorithmes de saturation analogique sont centralisés dans `FxBus::applyWarmSaturation()` (compilés avec les optimisations `-Ofast` et FPU matériel de `FxBus.cpp`) et appelés par `Synth::buildNewSampleBlock()` sur chaque timbre actif.

> [!TIP]
> **ADAA sans division par zéro ($\Delta u \to 0$) sur les profils `Warm` (Glue) et `Fuzz` :**
> L'ADAA classique nécessite d'évaluer $\frac{F(u) - F(u_{\text{prev}})}{u - u_{\text{prev}}}$, ce qui pose des risques d'instabilité numérique lorsque $u \approx u_{\text{prev}}$.
> Pour la saturation du PreenFM3, une **formulation algébrique exacte** a été déployée :
> $$\frac{F(u) - F(u_{\text{prev}})}{u - u_{\text{prev}}} = \frac{u + u_{\text{prev}}}{\sqrt{1 + k u^2} + \sqrt{1 + k u_{\text{prev}}^2}}$$
> Cette expression est **strictement sans branchement, sans division par zéro, et $C^\infty$-continue**. Elle ne diverge jamais, y compris au silence ou lors du changement dynamique de preset. Les états précédents sont stockés dans `.ram_d1` sans consommer le moindre octet de `DTCMRAM`.

Chaque timbre peut sélectionner individuellement son profil parmi 6 options équilibrées en loudness ($\pm 0.8\text{ dB}$) :
1. **`Off`** : Traitement neutre (contournement direct, zéro cycle CPU consommé).
2. **`Tape`** : Saturation bande magnétique. Modèle combinant une légère asymétrie quadratique ($x_{\text{drive}} = x + 0.12 x |x|$) générant de riches harmoniques paires (octave supérieure $H_2$, rondeur et chaleur dans le bas du spectre), suivie d'un écrêtage doux algébrique $\frac{x_{\text{drive}}}{\sqrt{1 + 0.35 x_{\text{drive}}^2}}$.
3. **`Tube`** : Saturation lampe triode (type 12AX7). Courbe de transfert asymétrique ($x - 0.12 x^2$) avec compression progressive douce et floraison harmonique dans les bas-médiums $\frac{x_{\text{drive}}}{\sqrt{1 + 0.38 x_{\text{drive}}^2}}$.
4. **`Warm` (Glue)** : Sommation console analogique avec **ADAA 1er ordre**. Saturation douce symétrique à décroissance harmonique pure, évitant tout décrochage brutal lors des sommations d'accords denses.
5. **`Drive`** : Overdrive / JFET Crunch. Saturation dynamique mordante (gain d'entrée $\times 1.6$, asymétrie diode $x_{\text{in}} - 0.10 x_{\text{in}} |x_{\text{in}}|$, soft-clipping algébrique $0.78 \frac{x_d}{\sqrt{1 + 0.65 x_d^2}}$).
6. **`Fuzz`** : High-Gain Fuzz / Studio Grit avec **ADAA 1er ordre**. Saturation agressive et tranchante avec biais asymétrique compensé DC, apportant grain rugueux et sustain important sans aliasing agressif.

### 3.2 Contrôle Unifié et Ergonomie Simplifiée (Channel Strip Dynamics)
- **Mixer (Bouton Voices)** : Le bouton physique 2 ("Voices") propose une ergonomie rapide à **2 pages** :
  1. *Number of voices* : Allocation polyphonique des timbres 1 à 6.
  2. *Dynamics* : Profil combiné de compression et de saturation analogique (*Off*, *Glue*, *Punch*, *Tube*, *Limit*, *Drive*, *Fuzz*), sélectionné instantanément par timbre.
- **Synergie sonore** : Chaque profil dynamique gère en symbiose le contrôle de dynamique (attaque, relâchement adaptatif, seuil, ratio, make-up gain) et la couleur harmonique associée.

### 3.3 Format de Fichier & Version de Patch (`PFM3_PATCH_VERSION 1.7f`)
- **Version de patch 1.7f** : `PFM3_PATCH_VERSION` a évolué en **`1.7f`** ([Common.h](file:///home/patvig/Documents/dev/preenfm3/firmware/Src/synth/Common.h#L31)).
- **Compactage mémoire de `FlashSynthParams`** :
  - La structure de persistance en Flash a été compactée pour tenir obligatoirement dans `ALIGNED_PATCH_SIZE - 5` ($\le 1019$ octets) afin de laisser intact le trailer de version de banque.
  - Les 6 rangées de phase d'opérateurs sont compactées en 2 flottants (`phase` et `warp`) au lieu de 4 flottants 16 octets (`FlashOperatorPhaseParams`).
  - La décimation du moteur est stockée sous la forme `decimation + 1.0f` afin que les presets initialisés à zéro retombent nativement sur `FM_DECIMATION_FULL` plutôt que sur `1-bit`.
  - La conversion de patch gère la rétrocompatibilité bidirectionnelle complète avec tous les presets antérieurs (< 1.7f).
- **Banques de Mixer** : Reste strictement en version historique `MIXER_BANK_VERSION6`.

---

## 4. Compresseur Musical Haute Définition (`SimpleComp`)

Le compresseur d'instrument d'origine (`chunkware_simple::SimpleComp`) utilisait un coude dur (*hard-knee*) abrupt, une enveloppe d'attaque/release linéaire figée et aucun gain de compensation (*make-up gain*). Il a été modernisé en un compresseur de bus musical et transparent :

### 4.1 Transition Parabolique Douce (*Soft-Knee*)
- Zone de transition parabolique continue d'ordre 1 ($C^1$) de largeur $W$ (en dB) insérée autour du seuil $[T - W/2, T + W/2]$ :
  $$\Delta = x_{\text{dB}} - T$$
  $$\text{over}_{\text{dB}} = \begin{cases} 0 & \text{si } \Delta \le -W/2 \\ \frac{(\Delta + W/2)^2}{2W} & \text{si } -W/2 < \Delta < W/2 \\ \Delta & \text{si } \Delta \ge W/2 \end{cases}$$
- Élimine toute distorsion de discontinuité harmonique sur les transitoires.

### 4.2 Relâchement Dynamique Adaptatif (*Program-Dependent Adaptive Release*)
- Le coefficient de relâchement est modulé en continu selon la profondeur de compression instantanée $\text{env}_{\text{dB}}$ :
  $$\text{adaptFactor} = \text{clamp}\Big(1.0 + 0.06 \cdot (\text{env}_{\text{dB}} - 4.0),\; 0.65,\; 1.50\Big)$$
  $$k_{\text{rel}} = \exp\!\left( -\frac{1}{\text{Release} \cdot \text{adaptFactor} \cdot F_s \cdot 10^{-3}} \right)$$
- Libération 35% plus rapide sur les transitoires percussifs courts (punch restauré) et relâchement plus long et stable sur les accords tenus (suppression du pompage).

### 4.3 Compensation de Gain Automatique & Affichage VU-mètre
- Gain de compensation calibré en dB combiné dans la rampe de réduction de gain :
  $$\text{Gain}_{\text{lin}} = 10^{\frac{\text{gr}_{\text{dB}} + \text{makeup}_{\text{dB}}}{20}}$$
- `SimpleComp::getCurrentVolume()` prend en compte le make-up gain pour afficher un niveau de sortie fidèle sur les VU-mètres de l'écran TFT.

### 4.4 Calibrage des Profils Dynamiques & Maximizer M8 (`Synth.cpp`)
Les algorithmes sont calibrés pour le gain réel du PreenFM3 (atténuation $\times 0.2$ dans `voicesToTimbre`, crête nominale à $0.18-0.20$) :
1. **`Off`** : Contournement direct.
2. **`Glue`** : Seuil -22 dB, Ratio 2.2:1, Knee 8.0 dB, Attaque 25 ms, Release 320 ms, Make-up +4.0 dB, saturation console `Warm` ADAA.
3. **`Punch`** : Seuil -24 dB, Ratio 10:1, Knee 2.0 dB, Attaque 30 ms, Release 50 ms, Make-up +8.5 dB, saturation Transistor Punch.
4. **`Tube`** : Seuil -18 dB, Ratio ~4.5:1, Knee 8.0 dB, Attaque 12 ms, Release 140 ms, Make-up +4.5 dB, saturation triode `Tube`.
5. **`Limit`** : Seuil -20 dB, Ratio 25:1 (*brickwall*), Knee 3.0 dB, Attaque 0.4 ms, Release 50 ms adaptatif, Make-up +7.0 dB, inspiré du Dirtywave M8.
6. **`Drive`** : Seuil -24 dB, Ratio ~6.25:1, Knee 5.0 dB, Attaque 6 ms, Release 100 ms, Make-up +7.0 dB, Overdrive asymétrique classe A.
7. **`Fuzz`** : Seuil -28 dB, Ratio 25:1, Knee 2.0 dB, Attaque 0.2 ms, Release 35 ms, Make-up +12.0 dB, saturation carrée `Fuzz` ADAA.

### 4.5 Neutralité Mémoire Absolue (0 Octet de `DTCMRAM`)
- Compactage des paramètres de `knee` et `makeup` en `uint8_t` (au quart de dB) dans les octets de rembourrage naturel (*structure padding*) de `SimpleComp`.
- `sizeof(chunkware_simple::SimpleComp)` demeure invariant à **32 octets**.

---

## 5. Moteur Rythmique et Arpégiateur Polyphonique Révisé

L'arpégiateur du PreenFM3 a bénéficié d'une refonte majeure sur le plan des algorithmes de déroulement, de la précision d'horloge et de la gestion de polyphonie :

### 5.1 22 Directions d'Arpège
Le moteur intègre désormais 22 modes de direction (0 à 21) :
- Modes classiques : `Up`, `Down`, `Up/Down`, `Down/Up`, `Converge`, `Diverge`, `Random`, `Walk`.
- Modes d'expression : `Strum` (défilement ultra-rapide type guitare), `Spiral`, `Pedal` (alternance basse fixe / mélodie), `Pendulum`, `Step2`, `Step3`, `Fold`, `Mirror`, `Repeat2`.
- Nouveaux modes avancés :
  - **`Stride`** : Alternance d'intervalles larges inspirée du piano stride jazz.
  - **`Leap`** : Sauts entrelacés de tierces et quartes (fusionnant et optimisant l'ancien mode `3rds`).
  - **`OctN`** : Octaviation automatique note par note sur chaque cycle.
  - **`User`** et **`Chord`** : Déclenchement d'accords complets polyphoniques.

### 5.2 Mode `Chord` Intelligent à Polyphonie Plafonnée (Anti-Mud & Économie CPU)
- **Problème initial** : En mode `Chord`, maintenir un accord complexe (ex. 5 ou 6 notes) déclenchait simultanément 5 ou 6 voix FM à chaque pas. Cela surchargeait immédiatement le budget CPU du STM32H7 et créait une bouillie harmonique saturée dans les bas-médiums.
- **Solution intelligente** :
  - Lorsque $\ge 4$ notes sont jouées, le mode `Chord` alterne automatiquement à chaque pas entre **les 2 notes les plus basses** et **les 2 notes les plus hautes**.
  - La polyphonie instantanée est ainsi **strictement plafonnée à 2 voix par pas**, préservant la clarté du mixage et divisant la charge CPU par 3 tout en conservant l'illusion d'un accord plein et animé.

### 5.3 Correction de la Dérive de Tempo de l'Horloge Interne (BPM Drift Fix)
- **Problème initial** : Le décrément de phase temporelle soustrayait l'entier tronqué `ticksEveyNCallsInteger_` au lieu de la valeur flottante `ticksEveryNCalls_`. Cette troncature systématique entraînait une dérive cumulative du tempo allant jusqu'à ~3% sur de longues séquences.
- **Correction** : Soustraction de la période en virgule flottante (`arpegiatorStep_ -= ticksEveryNCalls_`), garantissant une conservation parfaite de la phase d'horloge et une dérive de 0.000% par rapport au tempo configuré.

### 5.4 Moteur de Groove & Swing Ergonomique (Page 3)
- **10 Grooves curatés (`Grve` 0..9)** : Remplacement des paramètres complexes par 10 profils de patterns rythmiques prêts à l'emploi avec visualiseur dynamique 8 barres sur l'écran TFT.
- **Humanisation Pure (`Humn` 0..100)** : Micro-décalages de timing aléatoires subtils imitant le jeu humain.
- **Couplage Dynamique Swing-Vélocité** : L'atténuation de vélocité des pas swingués est calculée dynamiquement via `getArpSwingVelAttenCoeff()` en fonction directe du paramètre `Swng`, supprimant le besoin d'un encodeur dédié et améliorant le naturel du groove.

### 5.5 Step Modes & Masques d'Accents Euclidiens
- Nouveaux types de pas : `Dyad` (biphonie), `Oct-` (octave inférieure), `Slap` et `Rt*2` (double ratchet).
- Génération déterministe de variations d'accents et de ratchets par distribution euclidienne via `computeArpPresetMasks()`.
- Automatisation temps réel par contrôleurs **NRPN 516 à 525**.

### 5.6 Partitionnement Contrapuntique d'Accords en Multitimbral (`Mixer > Voices > Voice role`)
Pour permettre d'orchestrer plusieurs timbres empilés sur le même canal MIDI sans jamais perdre sa configuration lors du changement d'un preset sonore, un paramètre **`Voice role`** est intégré en **Page 2 du bouton `Voices` du Mixer** (`MixerInstrumentState::cptPart`, logé dans l'octet de *padding* après `int8_t pan` : **0 octet de `DTCMRAM` supplémentaire**, bus d'horloge inter-timbres en `.ram_d1`).
Sur l'écran du Mixer, les 6 encodeurs pilotent directement les Timbres 1 à 6 côte à côte (actif aussi bien en **jeu direct au clavier** qu'avec l'**arpégiateur**) :
- **`All`** : Toutes les notes de l'accord tenu (comportement standard).
- **`Bass`** : Pôle grave (`sorted_note(0)`).
- **`Tenor`** (*Cantus Firmus*) : Voix médiane-grave (`sorted_note(1)` ou `2`, *Strict Divisi* : n'entre qu'à partir de $\ge 2$ notes tenues) avec *voice-leading* conjoint minimal en jeu direct sur les accords de $\ge 4$ notes.
- **`Alto`** : Voix intermédiaire haute (`sorted_note(N - 2)`, *Strict Divisi* : n'entre qu'à partir de $\ge 3$ notes tenues).
- **`Soprano`** (*Descant*) : Sommet de l'accord (`sorted_note(N - 1)`, *Strict Divisi* : ne double pas une note de basse isolée lorsque plusieurs timbres partagent le canal).
- **`Inner`** (*Inner Voices*) : Cœur harmonique de l'accord (`1 .. N - 2`, *Strict Divisi* : n'entre que dès que $\ge 3$ notes sont jouées, excluant la basse et le soprano).
- **`Outer`** (*Outer Voices*) : Duo Basse + Soprano uniquement (`0` et `N - 1`).
- **`Upper`** (*Tout sauf la basse*) : Toutes les notes au-dessus de la basse (`1 .. N - 1`, *Strict Divisi* : n'entre qu'à partir de $\ge 2$ notes).
- **`Lower`** (*Tout sauf le soprano*) : Toutes les notes sous le soprano (`0 .. N - 2` dès $\ge 2$ notes, `0` sur 1 note).
- **`Even`** & **`Odd`** (*Entrelacement stéréo/timbral*) : Répartition en peigne des notes paires (`0, 2, 4...`) et impaires (`1, 3, 5...`, *Strict Divisi* dès $\ge 2$ notes).
- **`Above`** (*Solo au-dessus d'un accord*) : L'accord initial posé fixe un plafond silencieux ; toute note jouée **au-dessus** est capturée instantanément (0 ms), et relâcher la main droite coupe proprement le solo sans retomber dans l'accord tenu.
- **`Divisi`** (*Strict Auto-Divisi*) : Répartition automatique sans doublon d'unisson selon le rang $r$ du timbre parmi les timbres actifs partageant le même canal MIDI (le timbre de rang $r$ n'entre en jeu que lorsque $\ge r + 1$ notes sont maintenues et prend `sorted_note(r)`).
- **Axe orthogonal `Voice rule` (`Mixer > Voices` Page 3, 9 modes)** : Sauvegardé dans les 4 bits hauts de `cptPart` (0 octet de `DTCMRAM`, 100 % rétrocompatible `.mix`) pour ajouter Mémoire, Imitation & Dynamique à n'importe quel `Voice role` :
  - **Mémoire & Cascade** : `Cascd` (*Shift Register* inter-timbres : chaque nouvelle note pousse la précédente au timbre suivant), `Canon1` / `Canon2` (imitation décalée de 1 ou 2 notes/pas, combinable avec `Note Shift`), `Retro` (lecture rétrograde des 8 dernières notes), `Mirror` (mouvement contraire diatonique), `Smooth` (*voice-leading* conjoint minimal).
  - **Nuance dynamique** : `Soft` (`vel < 64` / pas non accentués), `Acnt` (`vel >= 80` / pas accentués d'arpège, avec boost $+24$ de vélocité).
- **Quantification temporelle anti-rebond & Micro-humanisation d'ensemble (Jeu direct)** : Une micro-fenêtre de capture à l'attaque (~8 ms / 12 blocs, étalée de **+2 ms par rang** avec ±3 de vélocité pour les ensembles multitimbraux) absorbe le décalage des doigts lors du plaquage d'un accord tout en donnant une respiration acoustique, et une fenêtre au relâchement (~16 ms / 24 blocs) coupe immédiatement la touche lâchée sans rebasculer vers les notes restantes lorsque tout l'accord est relevé.
- **Synchronisation automatique de l'horloge interne** : Dès qu'un timbre utilise un `Voice role` différent de `All` en horloge d'arpégiateur interne (`Int`), son BPM et sa phase se verrouillent automatiquement sur le 1er timbre actif partageant son canal MIDI.

---

## 6. Sous-système MIDI et Décodage NRPN / CC (`MidiDecoder.cpp`, `MidiDecoder.h`)

### 6.1 Déblocage de la Collision NRPN vs Step Sequencer (`decodeNrpn`)
- Le Step Sequencer est restreint à sa plage réelle : `(paramMSB == 2 || paramMSB == 3) && paramLSB < 16`. Tous les autres messages NRPN sont correctement acheminés vers les paramètres de synthèse du timbre, restaurant la communication bidirectionnelle 14-bit complète pour les Note Curves et Phases d'opérateurs.

### 6.2 Correction des Formules d'Index CC (`sendMidiCC`)
- **Correction IM4 (`ROW_MODULATION2`)** : Routage corrigé en `CC_IM3 + (encoder >> 1)`.
- **Correction IM6/Feedback (`ROW_MODULATION3`)** : Routage explicite vers `CC_IM_FEEDBACK` (CC 30) mis à l'échelle 0-127 (`newValue * 127.0f`).

### 6.3 Nouveaux Contrôles CC & NRPN Temps Réel
- **CC Dédiés** :
  - **CC 5 (`CC_GLIDE`)** : Vitesse de portamento / glide (`0.0` à `12.0`).
  - **CC 31 / 36 / 37 / 39** : Niveaux de mix et panoramiques des Opérateurs 5 et 6.
  - **CC 40 (`CC_TIMBRE_DRYWET`)** : Reverb Send du timbre courant.
  - **CC 41 (`CC_TIMBRE_DYNAMICS`)** : Profil dynamique du timbre (0 à 6).
  - **CC 42 (`CC_ENGINE_DECIMATION`)** : Décimation lo-fi (0 à 20).
  - **CC 43 (`CC_PLAY_MODE`)** : Mode de jeu (Poly, Mono, Legato).
  - **CC 44 (`CC_MFX_RETURN`)** & **CC 45 (`CC_MFX_PRESET`)** : Niveau et preset du Master FX.
- **NRPN Dédiés pour l'Éditeur Web et les DAWs** :
  - **NRPN 512..515** : Paramètres de mixeur et Master FX (Dry/Wet, Dynamics, MFX Return, MFX Preset).
  - **NRPN 516..525** : Paramètres complets de l'arpégiateur (Horloge, Direction, Division, Octaves, Gate, Pattern, Mode, Humanize, Groove, Swing).

---

## 7. Optimisation Mémoire et Récupération Sûre de DTCMRAM (+1.9 Ko)

### 7.1 Diagnostic du Startup STM32H7 (`startup_stm32h753vitx.s`)
- La mémoire ultra-rapide `DTCMRAM` (128 Ko à `0x20000000`) était saturée à plus de 99.7% (~350 octets libres).
- Le script de démarrage `startup_stm32h753vitx.s` ne met à zéro (`.bss`) que la plage `DTCMRAM` ; les sections `RAM_D1` ne sont pas remises à zéro au boot.
- L'approche retenue transfère les tables constantes pures de `.data` (DTCMRAM) vers `.rodata` (Flash) via la qualification `const`.

### 7.2 Qualification en `const` des Tables Lookup Immuables
- Déplacement vers la Flash (`.rodata`) :
  - `panTable[]` (`Timbre.cpp`, `Timbre.h`, `FxBus.h`) : **+1 028 octets** libérés.
  - `algoOpInformation[][]` (`Common.cpp`, `Common.h`, `Voice.cpp`) : **+768 octets** libérés.
  - `algoInformation[]` (`Common.cpp`, `Common.h`) : **+96 octets** libérés.

### 7.3 Bilan Mémoire
- **Gain total net sur la DTCMRAM : 1 892 octets (~1.9 Ko)** récupérés de façon 100% sûre en Flash, multipliant par plus de 6 la marge de sécurité en DTCMRAM (passant de ~350 octets à plus de 2 240 octets libres).
