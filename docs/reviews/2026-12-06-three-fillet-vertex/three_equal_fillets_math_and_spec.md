# SolidCraftTrivariate — jonction de trois congés égaux sur un cube

**Revue mathématique indépendante, 6 décembre 2026.** Les calculs peuvent être contrôlés en exécutant `verify_spherical_corner.py` (SymPy). Les constructions décrites ci-dessous constituent un témoin analytique et un contrat de réalisation, **pas** un patch Rust intégré ni une preuve de conformité aux interfaces du corpus.

## 1. Évolution et état du projet

- L'ancien chemin `embedded` préservait les parents NURBS par insertion de nœuds, mise à jour des contrôles et certificats, mais demandait des « parents de pli » canoniques.
- P3 puis `section_patches` ont fait tomber le nombre de parents et permis un planificateur à anneaux conforme sur 24 pièces. La première intégration des congés (B) réécrivait les contours et replanifiait les volumes : elle construisait les profils, mais pas des modifications persistantes des mêmes parents.
- Le chemin des capots a ensuite adopté des spans en hauteur, l'assemblage haut/bas, un champ localisé en hauteur et le certificat jacobien 3D. L'export est maintenant fait par région de conception (S1), et la composition des différents contours a été construite (S2).
- Un opérateur `section_patches::edit_cap(&NurbsBody, ...)` existe pour des segments droits à normale rationnelle, mais le plugin et de nombreux traitements à courbes peuvent encore emprunter `SectionHistory`, qui reconstruit depuis une recette (S3 incomplet).
- Au commit `cc5cc692`, le test `print_cube_three_edge_vertex` est `#[ignore = "diagnostic"]`: il appelle `SectionHistory`, traite **une** arête verticale et **le contour supérieur entier**, et n'est pas encore un test d'acceptation de trois arêtes choisies seules.

**Choix :** viser en premier le trièdre convexe orthogonal avec trois rayons égaux, sur géométrie rationnelle exacte. Pas de triangulation ni de replanification globale. Raccorder cette géométrie au chemin d'édition native plutôt que de valider seulement un nouvel export via l'historique reconstruit.

## 2. La limite tore → sphère

Soit `R` le rayon du congé vertical et `a` celui du capot. Le centre de l'arc horizontal créé par le congé vertical est `c=(R,R)`. Une direction circulaire d'angle `φ` est `n(φ)=(cos φ,sin φ)`. Le congé supérieur, pour `θ ∈ [0,π/2]`, a la surface :

\[
\mathbf S(\phi,\theta)=
\left(c_x-[R-a+a\cos\theta]\cos\phi,\;c_y-[R-a+a\cos\theta]\sin\phi,\;
H-a+a\sin\theta\right).
\]

L'offset transversal est `d(θ)=a(1−cos θ)` et la distance radiale résiduelle est

\[
\rho(\theta)=R-a+a\cos\theta.\tag{1}
\]

- `a<R` : surface torique régulière, grand rayon `R−a>0`, correspondant aux cas de Claude déjà acceptés.
- `a=R=r` : `ρ(π/2)=0` **seulement à la frontière**. La surface devient un morceau de sphère de centre `(r,r,H−r)` et de rayon `r`.
- `a>R` : `ρ` s'annule à un angle strictement intérieur puis change de signe. La carte torique change d'orientation ; l'admission demande un autre découpage/topologie. Ne pas assouplir le prédicat pour ce cas.

Dans `caps.rs`, `Field::admits` rejette aujourd'hui `rho + s * delta == 0`. Cette inégalité stricte traite la limite sphérique comme si elle était un repli intérieur. **Il est incorrect de simplement remplacer `>` par `>=` sans construire et certifier le cas limite.**

## 3. Surface sphérique exacte, rationnelle, sans racines irrationnelles

Utiliser `s,t∈[0,1]` et les demi-angles `φ=2 atan(s)`, `θ=2 atan(t)` :

\[
\begin{aligned}
q_s=1+s^2,&\quad A=1-s^2,\quad B=2s,\\
q_t=1+t^2,&\quad C=1-t^2,\quad D=2t. 
\end{aligned}
\]

Alors la portion sphérique extérieure du sommet vaut exactement

\[
\mathbf S(s,t)=\left(r-r\frac{AC}{q_sq_t},\;r-r\frac{BC}{q_sq_t},\;
H-r+r\frac{D}{q_t}\right),\tag{2}
\]

avec `S−(r,r,H−r)` de norme exactement `r`. Le bord `t=0` correspond au congé vertical (jonction sur le plan `z=H−r`), les bords `s=0` et `s=1` aux deux cylindres du dessus, et `t=1` à un point `(r,r,H)`. Les trois cylindres sont **tangents** à la sphère sur leurs arcs communs : leurs gradients implicites y coïncident avec celui de la sphère.

## 4. Volume NURBS tensoriel explicite : seulement 18 contrôles

Un remplissage local exact de l'octant de boule peut être paramétré sur un cube `(λ,s,t)∈[0,1]^3` :

\[
\boxed{\mathbf F(\lambda,s,t)=
\left(r-r\lambda\frac{AC}{q_sq_t},\;r-r\lambda\frac{BC}{q_sq_t},\;
H-r+r\lambda\frac{D}{q_t}\right).}\tag{3}
\]

Son image est exactement le **huitième de boule conservé** dans la petite boîte `[0,r]×[0,r]×[H−r,H]`. Sa frontière extérieure `λ=1` est la surface de (2), et les trois faces planes sont les trois interfaces de raccord potentielles.

Il s'agit d'une carte NURBS **de degrés `(1,2,2)`**, avec `2×3×3=18` contrôles homogènes :

- dans la base de Bernstein quadratique, les coefficients de `q` sont `[1,1,2]`, ceux de `A` et `C` sont `[1,1,0]`, ceux de `B` et `D` sont `[0,1,2]` ;
- pour `m∈{0,1}`, `i,j∈{0,1,2}`, poser `w_ij=q_i q_j` ;
- les contrôles sont

\[
\begin{aligned}
W_{mij}&=w_{ij},\\
X_{mij}&=r(w_{ij}-m A_i C_j),\\
Y_{mij}&=r(w_{ij}-m B_i C_j),\\
Z_{mij}&=(H-r)w_{ij}+mr q_iD_j.
\end{aligned}\tag{4}
\]

Tous les poids sont **strictement positifs**. Pour `r,H` entiers (ou adaptés à la grille entière du noyau), les quatre coordonnées homogènes de chaque contrôle sont entières. **Aucune approximation, aucun tétraèdre et aucune racine `sqrt(2)` n'est requis pour les trois congés circulaires.**

Le jacobien, avec l'ordre `(λ,s,t)`, est :

\[
\boxed{
J(\lambda,s,t)=
\frac{4r^3\lambda^2(1-t^2)}{(1+s^2)(1+t^2)^2}.}\tag{5}
\]

Il est **strictement positif à l'intérieur** (`λ>0`, `t<1`) et nul seulement sur des **frontières paramétriques déclarées** : `λ=0` (face réduite au centre de la boule) et `t=1` (face réduite à un segment). La carte est injective sur l'intérieur, car ses paramètres sont les coordonnées sphériques radiales et angulaires, monotones sur leurs intervalles. Les faces dégénérées sont admissibles au regard de D4 *si* les interfaces, la couverture et l'export sont réellement établis.

L'intégrale de `J` est

\[
V_\mathrm{octant\ conservé}=\frac{\pi r^3}{6},\qquad
V_\mathrm{octant\ retiré}=r^3\left(1-\frac\pi6\right).
\]

Pour `r=2 mm`, cela donne `3.811209795214 mm³` retirés **dans la seule petite boîte de coin** (pas dans la pièce entière).

**Attention à l'intégration.** Ce volume de 18 contrôles est un **témoin géométrique complet**, pas une preuve qu'il peut être inséré tel quel en préservant les cartes d'interface des parents du planificateur à anneaux. Il faut raccorder ses trois faces planes par des correspondances paramétriques exactes, potentiellement en éditant les parents immédiatement voisins. Une option prioritaire est de réaliser la même dégénérescence à l'intérieur des parents existants si la topologie de leur carte le permet. Sinon, une partition locale explicite et justifiée (D6) peut être nécessaire : ne jamais reconstruire toute la pièce par défaut.

## 5. Oracle de volume de la pièce entière, indépendant du noyau

Pour un cube de côté `L`, hauteur `H`, avec un seul congé vertical de rayon `R`, sa section a :

\[
P=4L-(2-\pi/2)R,
\qquad K=3+\pi/4,
\]

avec trois coins droits et un quart de cercle. Pour un décalage intérieur `d` avant changement de topologie :

\[
A(d)=A(0)-P d+K d^2.
\]

Le congé supérieur sur **tout le contour**, de rayon `a≤R`, retire en plus :

\[
V_\mathrm{cap}=Pa^2(1-\pi/4)-Ka^3(5/3-\pi/2).
\]

Le congé vertical retire `H R²(1−π/4)`. Donc

\[
\boxed{V_\mathrm{retiré}=H R^2(1-\pi/4)+
P a^2(1-\pi/4)-K a^3(5/3-\pi/2).}\tag{6}
\]

Valeurs pour `L=H=20 mm` :

| Congé vertical | Traitement supérieur (contour entier) | Volume total retiré |
|---|---|---:|
| `R=2 mm` | `a=1 mm` (congé) | **33.789170654841 mm³** — retrouve le résultat de Claude/SMLib |
| `R=2 mm` | `a=2 mm` (congé égal) | **82.200612200851 mm³** — **oracle d'acceptation à tester** |
| `R=3 mm` | `a=1 mm` (chanfrein) | **76.722725690852 mm³** — retrouve Claude/SMLib |

Pour la dernière ligne, la formule du chanfrein supérieur est `V_cap = P a²/2 − K a³/3`. Cet accord sur les deux lignes déjà exécutées valide l'usage de l'oracle dans la classe visée, sans le confondre avec une preuve globale de recouvrement par les parents NURBS.

## 6. Stratégie d'implémentation demandée à Claude

**Lot C0 — qualifier le cas limite exact.** Détecter géométriquement une jonction convexe orthogonale avec trois congés de même rayon et de vrais arcs circulaires. Ne pas tester des coordonnées, un ID ou `genXX`. Vérifier le rayon, les contacts, la place disponible et les intersections avec d'autres traitements. Ajouter la référence algébrique (2)–(5) au jeu de tests. L'égalité `R=a` constitue une **classe de construction**, pas une tolérance numérique.

**Lot C1 — construire et raccorder la carte dégénérée.** Essayer d'abord une modification native du support existant (insérer les nœuds de contact et construire le champ exact de coin sphérique sur ses parents) ; adapter les cartes Coons à la limite où l'arc devient un point. Si cette topologie ne permet pas de conserver une carte injective, recourir à **un patch local de type (3)**, de degré `(1,2,2)`, et à un raccord explicite des trois interfaces planes. Tout changement de partition persistante doit être local, tracé et motivé ; les parents hors support restent byte-identiques.

**Lot C2 — preuve et export.** `jacobian3` doit accepter la singularité déclarée sur la frontière **et pas un repli intérieur**. Pour le témoin (3), comparer le jacobien exact à (5), ou utiliser une factorisation de signe équivalente. Pour les parents réellement modifiés, certifier leurs cellules extraites et les interfaces après édition. Prouver la couverture (une décomposition disjointe, pas seulement la positivité du jacobien), les surfaces cylindriques et sphériques en contact `G1`, les volumes, et l'absence de recouvrement. Le writer STEP doit éliminer les arêtes dégénérées de zéro longueur, écrire les faces de conception adéquates et produire un seul solide fermé sans réparation.

**Lot C3 — en faire une fonctionnalité, pas un diagnostic.** Transformer `print_cube_three_edge_vertex` (`#[ignore]`) en **test assertif** du cas égal, avec volumes (6), certificats et contre-exemples. Vérifier translation, rotation/permutation des axes et homothétie ; rayons 0.5, 1, 2 mm si dégagement. Tester la séquence réelle sur corps natif rechargé : trois arêtes au même sommet (sans obligation de tout le contour), puis remplacement, opérations adjacentes, Undo/Redo, save/reopen, plugin ; garder un test distinct pour « contour supérieur entier » tant que le traitement partiel n'existe pas. Un refus doit être atomique.

**Hors de ce premier lot :** `a>R` (reconfiguration de topologie), congés de rayons inégaux, jonctions générales de surfaces non orthogonales, mélanges congé/chanfrein, et capots partiels au-delà du cas minimal nécessaire. Ne pas affaiblir `Field::admits` pour les traiter implicitement.

## 7. Critère de sortie

Un cube `20×20×20`, congé vertical `r=2` et congé supérieur **de même rayon** produit un seul corps natif, avec une surface de coin exactement sphérique (rayon 2, centre `(2,2,18)` pour le coin `(0,0,20)`), raccordée tangentiellement aux trois cylindres, volume total retiré **82.200612200851 mm³** si le contour supérieur entier est traité ; cellules certifiées, singularités paramétriques identifiées, SolidCraft fermé, parents hors support inchangés. Pour trois arêtes seules : même patch sphérique local, autre oracle pour le reste de la pièce, et historique natif conservé.
