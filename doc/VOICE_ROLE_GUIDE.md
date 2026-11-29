# Guide du Système `Voice role` (Orchestration & Contrepoint Multitimbral)

Le système **`Voice role`** transforme le **preenfm3** en un véritable ensemble polyphonique et contrapuntique. Lorsque plusieurs timbres partagent le **même canal MIDI** (en *stack*), chaque timbre extrait dynamiquement sa propre « partie » des accords joués au clavier — aussi bien en **jeu direct** qu'avec l'**arpégiateur**.

---

## 1. Philosophie & Accès dans l'Interface

- **Où le trouver** : Dans le menu **`Mixer`**, bouton **`Voices`** :
  - Page 1 : **`Number of voices`**
  - Page 2 : **`Voice role`** *(quelles hauteurs le timbre extrait)*
  - Page 3 : **`Voice rule`** *(mémoire, imitation contrapuntique, articulation & nuance)*
- **Édition simultanée des 6 Timbres** : Les 6 encodeurs règlent directement le rôle des Timbres 1 à 6 côte à côte.
- **Indépendance totale vis-à-vis des Presets** :
  - `Voice role` est sauvegardé dans le **Mixer** (`.mix`), et non dans les presets FM individuels.
  - Tu peux donc changer de son à la volée (preset PreenFM3, patch DX7, *New Preset* ou *Randomizer*) sans jamais perdre la répartition de ton ensemble.
  - De la même façon, **`Arp in Preset`** est réglé sur **`No`** par défaut (`Menu > Settings`), préservant tes réglages d'arpégiateur (`BPM`, `Dir`, `Ptrn`, `Div`, `Swng`, `Grve`, `Humn`, `Seed`, `Usr1..4`) lorsque tu explores de nouveaux timbres.

---

## 2. Les 13 Modes de `Voice role`

Dans les descriptions ci-dessous, les notes actuellement tenues au clavier sont triées en continu de la plus grave (`0`) à la plus aiguë (`N - 1`).

Le moteur fonctionne en **Strict Divisi** : un timbre ne double pas inutilement la note d'un autre timbre tant que le nombre de touches enfoncées n'a pas atteint son seuil d'entrée.

| Mode | Plage extraite | Seuil d'entrée (*Strict Divisi*) | Rôle musical & Comportement |
| :--- | :--- | :---: | :--- |
| **`All`** | `0 .. N - 1` | 1 note | Comportement standard : le timbre reçoit toutes les notes jouées. |
| **`Bass`** | `0` | 1 note | Capture uniquement la **note la plus grave**. Idéal en `Mono` ou `Unison` pour tenir la fondamentale quoi qu'il se passe à la main droite. |
| **`Tenor`** | `1` *(ou `1`/`2`)* | **2 notes** | Voix médiane-grave (*Cantus Firmus*). En jeu direct sur $\ge 4$ notes, applique une règle de **mouvement conjoint minimal (*voice-leading*)** entre les degrés `1` et `2` par rapport à sa note précédente. Avec l'arpégiateur sur $\ge 4$ notes, alterne entre `1` et `2`. |
| **`Alto`** | `N - 2` *(ou `N-3`/`N-2`)* | **3 notes** | Voix intermédiaire haute, juste sous la mélodie. Avec l'arpégiateur sur $\ge 4$ notes, parcourt `N - 3` et `N - 2`. |
| **`Soprano`** | `N - 1` | **2 notes** *(si stack)* / 1 note *(solo)* | Capture le **sommet de l'accord** (mélodie supérieure). S'il partage le canal avec d'autres timbres, il reste silencieux sur 1 seule note grave pour ne pas doubler la basse. |
| **`Inner`** | `1 .. N - 2` *(ancré)* | **3 notes** | Extrait uniquement le **cœur harmonique** de l'accord, en excluant la basse (`0`) et le soprano (`N - 1`). En jeu direct, verrouille son plafond sur l'accord initial ($\ge 3$ notes) afin qu'aucune mélodie ajoutée au-dessus (même en *legato*) ne déborde dans `Inner`. |
| **`Outer`** | `0` et `N - 1` | 1 note (`0`), puis 2 notes (`0`, `N-1`) | Encadre l'harmonie en ne gardant que les **deux pôles extrêmes** (duo Basse + Soprano). |
| **`Upper`** | `1 .. N - 1` | **2 notes** | **Tout sauf la basse.** Split dynamique sans point de coupure fixe sur le clavier : la basse est laissée au Timbre `Bass`, et tout le reste de l'accord va à ce timbre. |
| **`Lower`** | `0 .. N - 2` *(ancré)* | 1 note (`0`), puis 2 notes (`0..N-2`) | **Tout sauf le soprano.** Complémentaire d'un lead en `Soprano` / `Above` : garde la basse et les harmonies internes, et verrouille son plafond sur l'accord initial en jeu direct afin qu'aucune note ajoutée au-dessus (même en *legato* main droite) ne déborde dans `Lower`. |
| **`Even`** | `0, 2, 4, ...` | 1 note | Capture les notes d'indice **pair** dans l'accord trié. |
| **`Odd`** | `1, 3, 5, ...` | **2 notes** | Capture les notes d'indice **impair** dans l'accord trié. |
| **`Above`** | Dernière note au-dessus de l'accord | Au-dessus du socle initial *(0 ms)* | **Solo au-dessus d'un accord tenu** : l'accord posé en premier fixe un plafond silencieux ; toute note jouée **au-dessus** est captée instantanément en solo (et redevient silencieuse dès qu'on la relâche, sans retomber dans l'accord). |
| **`Divisi`** | Rang $r$ du stack | **$r + 1$ notes** | **Auto-Divisi orchestral** : parmi les timbres actifs partageant le même canal MIDI, le 1er timbre ($r = 0$) joue à partir d'1 note (`0`), le 2e ($r = 1$) entre à la 2e note (`1`), le 3e ($r = 2$) à la 3e note (`2`), etc. Le timbre le plus haut gradé récupère également les notes supplémentaires au-delà de son rang. |

---

## 2 bis. Les 9 Modes de `Voice rule` (Page 3 — Mémoire, Imitation & Nuance)

Indépendant de `Voice role`, **`Voice rule`** (`Mixer > Voices` page 3) applique en temps réel des règles de mémoire, d'imitation contrapuntique, de conduite des voix et de dynamique, aussi bien en **jeu direct** qu'avec l'**arpégiateur** :

| Mode | Famille | Inspiration historique / modulaire | Comportement musical & Technique |
| :--- | :--- | :--- | :--- |
| **`All`** | Standard | — | Comportement normal : aucune transformation de hauteur ni filtrage d'attaque. |
| **`Cascd`** | Mémoire | **Serge ASR** (*Analog Shift Register*), Oberheim *Four Voice* | **Cascade (Registre à décalage)** : en multi-timbres sur le même canal, le timbre de rang $r$ joue la note d'il y a $r$ attaques (une mélodie à 1 doigt se déploie en accord mouvant à travers les timbres). Sur un timbre polyphonique isolé, empile les $N$ dernières notes en arpège tenu. |
| **`Canon1`** | Imitation | Canon classique (*Dux / Comes*, Bach), Laurie Spiegel (*Music Mouse*) | **Canon à 1 temps** : rejoue la note enregistrée 1 attaque (ou 1 pas d'arpège) plus tôt. À combiner avec `Note Shift` (`+7`, `+12`, `-12`) pour un canon à la quinte ou à l'octave qui suit le rubato du jeu au clavier. |
| **`Canon2`** | Imitation | Strette de fugue à 3 voix | **Canon à 2 temps** : rejoue la note enregistrée 2 attaques (ou 2 pas d'arpège) plus tôt. Permet une strette à 3 timbres (`All` + `Canon1` + `Canon2`). |
| **`Mirror`** | Imitation | *L'Art de la Fugue* (Bach), *Mikrokosmos* (Bartók), Harmoniseurs Eventide | **Mouvement contraire diatonique** : sur 1 note, réfléchit la mélodie autour du **2e degré (axe dorien)** de la tonalité diatonique détectée sur **toutes les notes brutes du canal MIDI** (12 dernières notes + accord tenu : `Ré` en Do maj, `Fa` en Mib maj, `La` en Sol maj…), garantissant `Tonique ↔ Tierce` dans les 12 tonalités. Sur un accord tenu ou en arpège, inverse l'ordre des degrés (`Basse ↔ Soprano`) et le balayage des octaves. |
| **`Retro`** | Imitation | *Canon Cancrizans* (Bach), Messiaen, séquenceurs ER-101 / Metropolix | **Rétrograde** : relit à rebours le tampon circulaire des dernières notes mémorisées (jusqu'à 8 notes) à chaque nouvelle attaque ou pas d'arpège. |
| **`Smooth`** | Voice-Leading | Harmonie classique à 4 voix (*Loi du plus court chemin*), Ambika / Yarns | **Conduite des voix minimale** : replie les sauts d'accord (`< 18` demi-tons) par octaves ($\pm 12$) dans un rayon de $\pm 6$ demi-tons (renversements conjoints automatiques), tout en suivant naturellement les sauts de registre volontaires ($\ge 18$ demi-tons / 1,5 octave) sans jamais piéger dans les basses. |
| **`Soft`** | Dynamique | *Velocity Zone Switching* (Kurzweil K2000, Yamaha TX802, Roland JV/XV) | **Couche dynamique Piano** : ne déclenche que sur les notes douces (`velocity < 64`, et pas non accentués dans l'arpégiateur) sans jamais couper les autres voix lors des attaques fortes. |
| **`Acnt`** | Dynamique | Circuit d'**Accent Roland TB-303** & séquenceurs Elektron | **Couche dynamique Forte / Accent** : ne déclenche que sur les attaques appuyées (`velocity >= 80`, ou pas accentués de l'arpégiateur) avec un boost dynamique franc de **$+24$** (plafonné à `127`), sans couper la note tenue si une note douce est jouée entre-temps. |

---

## 2 ter. Origines Musicales & Inspirations des Règles `Voice rule`

Chaque règle `CPT_RULE` transpose en temps réel un mécanisme éprouvé issu soit de la **synthèse modulaire et des polysynths historiques**, soit du **contrepoint classique et de l'écriture algorithmique** :

### A. Synthèse Modulaire & Polysynths Historiques
1. **`Cascd` — *L'Analog Shift Register (ASR)***
   - **Référence** : Le module **Serge ASR (Analog Shift Register)** conçu par Serge Tcherepnin dans les années 1970 (repris en Eurorack par Intellijel *Shifty*, Make Noise, Doepfer A-152), ainsi que les modes de rotation de voix des **Oberheim Four Voice / Eight Voice** et du **Korg Mono/Poly**.
   - **Principe** : Une chaîne de *Sample & Hold* en cascade. À chaque impulsion de clavier, la nouvelle hauteur entre dans le Timbre 1 pendant que la hauteur précédente glisse vers le Timbre 2, puis vers le Timbre 3, etc. Une simple gamme jouée à un seul doigt génère ainsi une traînée polyphonique et multitimbrale qui se déploie dans le panorama stéréo.
2. **`Soft` & `Acnt` — *Velocity Cross-Switching & Accent TB-303***
   - **Référence** : Le *Velocity Switching* des synthés multitimbraux et samplers des années 1980–1990 (**Yamaha TX802**, **Kurzweil K2000**, **Roland JV/XV**) en jeu direct, et le circuit d'**Accent de la Roland TB-303** en mode arpégiateur.
   - **Principe** : Permet de superposer sur le même canal MIDI un timbre doux (`Soft`, `vel < 64`, ex. piano électrique ou nappe boisée) et un timbre incisif (`Acnt`, `vel >= 80` avec boost `+24`, ex. attaque cuivrée, cloche FM ou slap basse) qui ne s'allume que lorsque vous appuyez fort sur le clavier ou sur les pas accentués du pattern d'arpège.

### B. Contrepoint Classique (Renaissance, Bach) & Musique Algorithmique
1. **`Canon1` & `Canon2` — *Imitation Canonique par Événements (Dux / Comes)***
   - **Référence** : Les canons de la Renaissance (Josquin des Prez, Palestrina) et de **J.S. Bach** (*Variations Goldberg*, *L'Offrande Musicale*), ainsi que les systèmes d'imitation interactive de **Laurie Spiegel** (*Music Mouse*, 1986).
   - **Principe** : Contrairement à un délai audio figé en millisecondes, le *Comes* (voix suiveuse) est retardé d'un **nombre exact d'attaques** (`1` ou `2` notes). Vous pouvez ainsi accélérer, ralentir (*rubato*) ou marquer des silences sans jamais désynchroniser l'imitation. Associé au `Note Shift` du Mixer (`+7` pour la quinte, `±12` pour l'octave), il génère instantanément une réponse de fugue.
2. **`Mirror` — *Contrepoint par Mouvement Contraire Diatonique***
   - **Référence** : Les *Contrapunctus XII & XIII* (*Fugues en miroir*) de *L'Art de la Fugue* de **J.S. Bach**, la symétrie axiale de **Béla Bartók** (*Mikrokosmos*) et les harmoniseurs diatoniques intelligents (**Eventide H3000**).
   - **Principe** : Toute montée mélodique produit une descente symétrique autour du **2e degré (axe dorien)** de la tonalité détectée (`Ré` en Do majeur, `Fa` en Mib majeur, `La` en Sol majeur…). Un détecteur harmonique partagé par canal MIDI analyse en continu les 12 dernières notes brutes reçues (avant filtrage par `Voice role` / `Soft` / `Acnt`) ainsi que l'accord actuellement tenu, assurant une réflexion bijective et juste dans les 12 tonalités majeures et mineures naturelles (`Tonique ↔ Tierce`).
3. **`Retro` — *Canon Cancrizans (Rétrograde)***
   - **Référence** : Le *Canon Cancrizans* (« canon en crabe » de *L'Offrande Musicale* de Bach), les modes rétrogrades d'Olivier Messiaen et les séquenceurs Eurorack modernes (**Orthogonal Devices ER-101**, **Intellijel Metropolix**).
   - **Principe** : Parcourt le tampon circulaire des dernières notes jouées en sens inverse du temps, créant des symétries mélodiques croisées avec la phrase en cours.

### C. Harmonie Classique & Conduite des Voix (*Voice Leading*)
1. **`Smooth` — *Loi du Plus Court Chemin (Parsimonious Voice Leading)***
   - **Référence** : La règle fondamentale de l'harmonie classique à 4 voix et de la théorie néo-riemannienne (minimiser le chemin mélodique parcouru par chaque voix entre deux accords), reprise dans les moteurs d'*Auto-Inversion / Smart Voicing* (**Mutable Instruments Ambika / Yarns**, **Retrokits RK-002**).
   - **Principe** : Replie automatiquement les écarts d'accord (`< 18` demi-tons) par transposition d'octave (`±12` demi-tons) pour rester dans un rayon de `±6` demi-tons (renversements les plus conjoints), tout en laissant passer les sauts de registre volontaires (`>= 18` demi-tons / 1,5 octave) afin de pouvoir changer librement d'octave sur le clavier.

---

## 3. Comportement Temps Réel & Précision de Jeu

### A. Quantification temporelle anti-rebond (Jeu direct, Arp `Off`)
Lorsqu'un timbre utilise `Voice role != All` sans arpégiateur, deux micro-fenêtres temporelles (à la fréquence de bloc de 1500 Hz) rendent le jeu au clavier fluide et naturel :
1. **Fenêtre de capture à l'attaque (~8 ms / 12 blocs) + Micro-humanisation d'ensemble** : Absorbe le léger décalage naturel entre les doigts quand on plaque un accord, et étale subtilement l'entrée des timbres empilés sur le même canal (**+2 ms par rang** et ±3 de vélocité) pour briser l'effet « bloc numérique figé » (*excepté `Above` en solo, qui répond à 0 ms*).
2. **Fenêtre anti-rebond au relâchement (~16 ms / 24 blocs)** : Dès qu'une touche est relâchée, la voix qui la jouait s'arrête **immédiatement** (0 ms de retard sur le Note Off), mais la réattribution des autres voix vers les touches restantes attend 16 ms. Ainsi, lorsque tu lèves la main d'un accord de 3 ou 4 notes, **aucun timbre ne re-déclenche fugitivement la note d'à côté**.

### B. Timeout automatique de fin de phrase (Mémoire & Tonalité)
Pour permettre un jeu *staccato* fluide sans jamais polluer le morceau suivant après une pause :
- **Après ~3 secondes de silence complet** (aucune touche tenue, pas de pédale de Sustain, arpégiateur inactif) : la mémoire de phrase (`Cascd`, `Canon1`, `Canon2`, `Retro`, `Smooth`, axe `Mirror`) se réinitialise automatiquement.
- **Après ~6 secondes de silence complet** : le détecteur de tonalité du canal MIDI (`Mirror`) est également effacé afin de repartir sur une ardoise vierge pour un nouveau morceau.

### C. Synchronisation automatique de l'horloge d'arpégiateur
Dès qu'un timbre a `Voice role != All` ou `Voice rule != All` et que son arpégiateur est en horloge interne (`Int`), son **BPM et sa phase de départ se verrouillent automatiquement** sur le premier timbre actif partageant son canal MIDI (`masterTimbre`).
- Changer le BPM du 1er timbre pilote tout l'ensemble.
- Chaque timbre conserve en revanche sa **propre division rythmique** (`1/4`, `1/8`, `1/16`, `1/8T`...), sa **propre direction** (`Up`, `Down`, `Converge`...) et son **propre pattern**, ouvrant la porte à des polyrythmies et contrepoints d'arpèges verrouillés.

---

## 4. Configurations Types & Exemples de Jeu

### 1. Le « Split Dynamique Sans Frontière » (2 Timbres)
*Plus besoin de définir une note de séparation fixe (`First Note / Last Note`) : la frontière suit ta main gauche partout sur le clavier.*
- **Timbre 1 (`Bass`)** — Mode `Mono` ou `Unison` (1–2 voix) : Basse FM profonde ou acide (`FILTER_TEEBEE`).
- **Timbre 2 (`Upper`)** — Mode `Poly` (4–6 voix) : Pad électrique, orgue ou arpège cristallin.
- **Jeu** : Si tu joues une ligne de basse à 1 doigt, seule la Basse sonne. Dès que tu plaques 2, 3 ou 4 notes, le Timbre 2 s'ouvre au-dessus sans jamais brouiller la fréquence fondamentale de la basse.

### 2. Le Trio Classique : Basse + Arpège Interne + Lead (3 Timbres)
*Inspiré de l'architecture d'arrangement des Roland Jupiter-X / Korg Wavestate.*
- **Timbre 1 (`Bass`)** — `Mono`, Arp `Off` (ou `1/4`) : Tient le socle harmonique.
- **Timbre 2 (`Inner`)** — `Poly`, Arp `Int` en `1/16` (`Up/Down` ou `Converge`) : Scintille entre la basse et la mélodie sur les tierces et septièmes de l'accord.
- **Timbre 3 (`Soprano`)** — `Mono/Legato`, Arp `Off` (ou un `Unison` expressif avec `Glide`) : Met en valeur la note supérieure de tes accords comme un thème de soliste.

### 3. Le Quatuor Orchestral `Divisi` (4 Timbres)
- **Timbres 1 à 4** — Tous réglés sur **`Divisi`**, `1` voix chacun (avec 4 timbres différents : ex. Contrebasse FM, Basson/Cor, Cordes chaudes, Flûte/Cloche).
- **Jeu** :
  - 1 note $\to$ Solo grave (Timbre 1).
  - 2 notes $\to$ Duo (Timbres 1 + 2).
  - 3 notes $\to$ Trio (Timbres 1 + 2 + 3).
  - 4 notes $\to$ Quatuor complet réparti sans aucun unisson !

### 4. Le Rebond Stéréo en Peigne (`Even` / `Odd`) (2 Timbres)
- **Timbre 1 (`Even`)** — Panoramique à gauche (`-35`), son percussif bois/marimba, Arp `1/16` `Up`.
- **Timbre 2 (`Odd`)** — Panoramique à droite (`+35`), son métallique/cloche FM, Arp `1/16` `Down`.
- **Jeu** : Sur un accord de 4 notes, les degrés 1 et 3 partent à gauche pendant que les degrés 2 et 4 partent à droite en sens inverse — créant un dialogue stéréo immédiat sans jamais empiler deux timbres sur la même note.

### 5. L'Accord Tenu + Solo Libre (`Lower` / `Inner` + `Above`) (2 Timbres)
- **Timbre 1 (`Inner` ou `Lower`)** — `Poly`, nappe douce avec un long Release ou pédale de Sustain.
- **Timbre 2 (`Above`)** — `Mono` ou `Legato`, son de Lead expressif.
- **Jeu** : Tu plaques un accord de la main gauche pour poser la nappe (le Timbre 2 reste silencieux), puis tu joues ta mélodie de la main droite au-dessus de l'accord. Dès que tu relâches la main droite, le Timbre 2 se tait proprement sans retomber dans l'accord main gauche.

---

## 5. Suggestions de Contrepoint avec l'Arpégiateur

Tu peux recréer les **4 mouvements classiques du contrepoint** en combinant `Voice role` et les paramètres de l'arpégiateur sur un même canal MIDI :

| Mouvement contrapuntique | Réglage Timbre A | Réglage Timbre B | Résultat musical |
| :--- | :--- | :--- | :--- |
| **Mouvement Oblique** *(une voix fixe, l'autre bouge)* | `Bass`, Arp `Off` *(ou Arp `1/4`)* | `Upper`, Arp `1/16` (`Up` ou `Walk`) | La basse reste ancrée et stable pendant que les voix supérieures tissent des motifs rapides autour d'elle. |
| **Mouvement Contraire** *(l'une monte, l'autre descend)* | `Lower`, Arp `1/8`, Dir `Up` | `Upper` (ou `Soprano`/`Alto`), Arp `1/8`, Dir `Down` | Les deux registres s'écartent (`Diverge`) ou se croisent harmoniquement en miroir. |
| **Mouvement Parallèle** *(mêmes intervalles, registre décalé)* | `Even`, Arp `1/8`, Dir `Up`, `Note Shift = 0` | `Odd`, Arp `1/8`, Dir `Up`, `Note Shift = 0` *(ou `+12`)* | Les deux timbres montent en tierces/sixtes décalées ou en imitation d'octave. |
| **Contrepoint de 3e / 4e Espèce** *(polyrythmie & syncopes)* | `Bass`, Arp `1/4`, Groove `0` | `Inner`, Arp `1/8T` ou `1/16`, Groove `3 (MPC)` + `Swing 25%` | 3 ou 4 notes d'ornementation dans les voix internes contre 1 note de basse par temps, avec un décalage de groove organique. |

### Astuce de Sound Design : « Micro-Contrepoint FM »
Lorsque deux timbres en `Voice role` jouent ensemble sur le même canal, évite de leur donner le même spectre FM :
- Donne un son **riche en fondamentales et pauvre en harmoniques** (ratio `1.0`, faible `IM`) au timbre en `Bass`.
- Donne un son **riche en formants ou partiels impairs** (ratios `2.0`, `3.0` ou `s_q4` + filtre `BandPass` / `Ap4D`) aux voix `Inner` / `Tenor` / `Alto`.
- Donne une **attaque rapide ou brillante** (enveloppe courte ou `FM HQ`) au timbre `Soprano` ou `Odd`.

L'oreille sépare ainsi chaque voix non seulement par sa **hauteur**, mais aussi par son **timbre**, donnant l'illusion d'un ensemble acoustique ou modulaire complexe à partir d'un seul clavier.

---

## 6. Réflexion Architecturale : Polyphonie vs Monophonie dans les Règles Séquentielles

Comment appliquer des règles fondamentalement séquentielles (**canon**, **registre à décalage**, **rétrograde**, **augmentation**) à un clavier qui envoie souvent des **accords polyphoniques** ? Dans les synthétiseurs, séquenceurs et outils de contrepoint temps réel, 4 grandes stratégies existent :

| Stratégie | Solutions de référence | Principe | Forces & Limites |
| :--- | :--- | :--- | :--- |
| **1. Extracteur de voix $\to$ Règle séquentielle** *(Voice Splitting + Monophonic Engine)* | **Mutable Instruments Yarns / Ambika**, **Oberheim Four/Eight Voice**, **Roland Jupiter-X**, **preenfm3** (`Voice role` $\to$ `Voice rule`) | Un premier étage extrait une ligne mélodique claire (`Bass`, `Soprano`, `Tenor`, `Alto`, `Above`…), puis la règle séquentielle agit sur cette ligne sans ambiguïté. | **Très musical en multitimbral** : un accord de 4 notes devient 4 lignes contrapuntiques indépendantes. En revanche, un timbre seul en `All` + `Canon1` reste monophonique. |
| **2. File de paquets d'accords** *(Chord-Slot History / Polyphonic Shift Register)* | **Conductive Labs NDLR**, **Squarp Pyramid / Hapax**, **Intellijel Shifty** *(Poly)*, **Max for Live** *(Poly-Echo)* | Chaque case de l'historique mémorise un **accord complet** (`notes[4]`, `count`) capturé dans une fenêtre de ~10–15 ms. | **100 % polyphonique et compatible rubato** : à 1 doigt c'est un canon mélodique ; en accords (`Do maj` $\to$ `Sol maj`), `Canon1` superpose des accords décalés (polychords / suspensions). Sensible aux accords joués en *arpeggiato* lent (`> 15 ms`). |
| **3. Sérialisation implicite** *(Chord-to-Stream)* | **Serge ASR**, **Korg Mono/Poly**, **Elektron Digitone / Monomachine** | Les notes d'un accord simultané sont triées (grave $\to$ aigu ou ordre de frappe) et poussées **une par une** dans le registre à décalage. | Permet à `Cascd` de se comporter comme un `Divisi` immédiat sur un accord plaqué et comme un canon en cascade à 1 doigt. |
| **4. Retard temporel par voix** *(MIDI Echo / Poly-Delay)* | **Yamaha DX7 / Montage**, **Korg Wavestate / Karma**, **Logic Pro** *(MIDI Delay)* | Chaque événement NoteOn/NoteOff est retardé d'une durée d'horloge fixe (noire, croche…) plutôt que d'un nombre d'attaques. | Transparent en polyphonie et arpèges, mais **dépend d'un tempo fixe** (incompatible avec le jeu libre *rubato*). |

### Positionnement actuel du preenfm3 & Piste d'évolution
- **Aujourd'hui** : le preenfm3 combine la **Stratégie 1** (`Voice role` extrait le pool, puis `Canon1`, `Canon2`, `Retro` opèrent sur un historique d'1 note par attaque) avec un traitement **nativement polyphonique** pour **`Mirror`** (permutation des degrés sur accord tenu) et **`Smooth`** (renversement conjoint sur toutes les voix de l'accord).
- **Évolution possible (Stratégie 2)** : remplacer `histNotes[8]` par un tampon de 8 *Chord-Slots* (jusqu'à 4 notes par slot en `.ram_d1`, soit **0 octet de DTCMRAM**) permettrait à `Canon1`, `Canon2` et `Retro` de retarder ou rétrograder des **accords complets** en mode `Poly`, tout en conservant un comportement strictement identique en jeu mélodique à 1 note.
