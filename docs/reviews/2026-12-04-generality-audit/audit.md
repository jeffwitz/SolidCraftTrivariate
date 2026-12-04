# SolidCraftTrivariate — audit des blocages de généralisation

**Date : 4 décembre 2026. Nature : revue de code, analyse mathématique et plan proposé.**

Révisions examinées :

- `main` : `1b1c5f9553536d3b25d33ac3a11e0ad982f9e9b4` ;
- `claude/edge-generality-sweep` : `bad7788eeef76fed73621b9f81018f31891b6774`.

Cette revue n'apporte aucune modification au dépôt. Les scripts joints sont des témoins mathématiques autonomes, pas un patch de production. Aucune campagne Rust T3, aucun test de plugin ni aucune qualification complète n'ont été relancés. Les calculs exacts des témoins ont été exécutés.

## 1. Diagnostic

**Je ne vois pas d'impasse démontrée du noyau à volumes NURBS persistants. Je vois un problème d'organisation de la construction, des contraintes trop étroites prises pour des nécessités mathématiques, et une géométrie de jonction insuffisamment spécifiée.**

La passation isole utilement le sommet partagé, les éventails presque plats et l'allocation du pli. Mais ses conclusions doivent être corrigées :

1. Une préparation locale régulière 2×2 existe avant traitement, y compris au sommet rentrant. Une carte et son inverse sont donnés ci-dessous.
2. L'entrée exacte du test `nearly_flat_corner_cell_refuses` admet un autre collier local avec la même frontière extérieure. Le script joint le vérifie en arithmétique rationnelle.
3. La table des intersections de congés G3 contient des hypothèses fausses pour les coins rentrants et trop générales pour les rayons différents.
4. Une allocation issue d'une distance géométrique est compatible avec une politique adimensionnelle : `taille = facteur sans dimension × dégagement`.
5. Le partage de parents doit conduire à une reconstruction couplée, pas à la suppression isolée d'un refus.

## 2. État du projet

`main` a dépassé l'ancien stade des blocs de Bézier persistants : parents NURBS, bases adaptatives, opérateur public natif, persistance/rejeu et intégration SolidCraft sont documentés. Les capacités sont néanmoins portées par plusieurs routes :

| Route | Classe actuelle |
|---|---|
| `embedded_edge_edit` / `nurbs_fold_edit` | Plis préparés le long de l'extrusion ; terminaison de poche restreinte |
| `curved_parent_edit` | Contour fermé d'ouverture dans un collier compatible |
| `exterior_parent_edit` | Arête extérieure droite dans ces couches ; certaines jonctions de chanfreins |

La branche `bad7788` ajoute un balayage commun, une extension des éventails et des notes. Elle n'implémente pas encore G2/G3. Le changement de collier utilise des prédicats géométriques ; il ne reconnaît pas les noms de fixtures.

Les **20 corps préparés sur 24** sont un résultat d'inventaire rapporté par la branche, pas un taux de réussite de tous les traitements. La campagne complète n'est pas terminée. Le balayage mesure `q` avant préparation, demande seulement un succès parmi toutes les opérations/tailles d'une arête, et saute le remplacement si l'une des deux opérations initiales est refusée. Il faut conserver cette exploration, puis ajouter des obligations positives explicites.

Sources : [STATUS](https://github.com/jeffwitz/SolidCraftTrivariate/blob/1b1c5f9553536d3b25d33ac3a11e0ad982f9e9b4/docs/STATUS.md), [capacités](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bad7788eeef76fed73621b9f81018f31891b6774/docs/capabilities/embedded-edge-treatments.md), [balayage](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bad7788eeef76fed73621b9f81018f31891b6774/tests/edge_generality_sweep.rs).

## 3. P1 : une carte régulière explicite avant traitement

Soient `a,b` les deux rayons du contour issus du sommet et `c` un vecteur axial dirigé vers l'intérieur de l'extrusion. Ils sont linéairement indépendants. Posons `s=+1` pour le coin convexe et `s=-1` pour le coin rentrant, puis

\[
M=s(a+b),\qquad d=M+c.
\]

Sur `[-1,1]² × [0,h]`, avec `h>0`, définir

\[
F(u,v,w)=u_+a+(-u)_+b+v_+M+(-v)_+c+w d,
\qquad t_+=\max(t,0).
\]

La face `w=0` se compose de deux secteurs latéraux et de deux secteurs coplanaires du dessus. Les trois arêtes physiques sont trois demi-lignes intérieures de nœuds. La quatrième est une couture plane sur le dessus. Chaque arête ouverte possède deux spans incidents ; le sommet lui-même est commun aux quatre spans.

Cette carte est un parent B-spline polynomial de degré `(1,1,1)`, avec un nœud intérieur en `u=0` et `v=0`. Elle comporte quatre spans et tous les poids valent 1.

### Orientation

Dans les quatre quadrants de `(u,v)`, les deux premières dérivées sont choisies parmi `(a,-b)` et `(M,-c)`, la troisième étant `d`. Par multilinéarité du déterminant :

\[
\det DF=s\det(a,b,c).
\]

Le signe est donc strictement identique sur les quatre spans. Une permutation des paramètres permet de l'orienter positivement. Les dérivées peuvent sauter aux nœuds C0 : la propriété porte sur les dérivées unilatérales de chaque span, pas sur une différentiabilité inexistante au pli.

### Injectivité

Écrivons les coordonnées physiques dans la base `(a,b,c)` sous la forme `(X,Y,Z)`.

Pour le coin convexe, un inverse est

\[
u=X-Y,\qquad v=\min(X,Y)-Z,\qquad
w=\min(X,Y,Z).
\]

Pour le coin rentrant :

\[
u=X-Y,\qquad v=-Z-\min(X,Y),\qquad
w=\min\{Z,-\min(X,Y)\}.
\]

La substitution restitue `(u,v,w)`. L'injectivité ne découle donc pas seulement du signe du Jacobien : elle est donnée par cet inverse explicite. Aucun span n'est effondré et aucune face n'est singulière.

### Limites

Cette formule prouve **la préparation locale avant traitement**. Elle ne prouve ni le raccord à l'enveloppe fixée par le planificateur actuel, ni l'existence des mises à jour de contrôles après tous les congés TT/TK. Une transformation affine transmet la préparation à tout angle non dégénéré ; elle ne transmet pas un cercle à un cercle. Les éditions métriques doivent être recalculées dans la géométrie physique.

Le script `verify_corner_map.py` vérifie les déterminants sur plusieurs bases rationnelles et des compositions carte/inverse. La preuve universelle est l'identité et l'inverse ci-dessus ; les exemples exécutés ne les remplacent pas.

## 4. La géométrie de jonction G3 doit être corrigée

### Coin rentrant : même rayon ne signifie pas deux coniques d'intersection

Considérons le matériau local

\[
z\le0,\qquad x\le0\ \text{ou}\ y\le0.
\]

Le congé rentrant de l'arête verticale a pour axe `(r,r,z)`. Le congé convexe de l'arête du dessus parallèle à `x`, sur `y=z=0`, a pour axe `(x,-r,-r)`.

Les cylindres vérifient

\[
(x-r)^2+(y-r)^2=r^2,
\]
\[
(y+r)^2+(z+r)^2=r^2.
\]

La première impose `0≤y≤2r`, la seconde `-2r≤y≤0`. Leur intersection réelle impose donc `y=0`, puis `x=r` et `z=-r`. Elle est réduite au point `(r,0,-r)`. Il n'existe pas la courbe conique d'onglet présupposée par la table G3 pour ce TK rentrant.

Il faut définir la transition voulue entre un traitement ajoutant de la matière et un traitement en retirant : son matériau, sa frontière, les contacts et la continuité souhaitée. Un volume égal à celui d'une ancienne PR ne suffit pas à définir cette géométrie.

### Rayons différents : le genre 1 générique ne s'applique pas automatiquement

Deux congés adjacents du dessus d'une boîte donnent par exemple

\[
(y-r_1)^2+(z+r_1)^2=r_1^2,
\]
\[
(x-r_2)^2+(z+r_2)^2=r_2^2.
\]

Au point `(r2,r1,0)`, les gradients sont colinéaires : `(0,0,2r1)` et `(0,0,2r2)`. L'intersection est singulière. On ne peut donc pas lui appliquer directement la conclusion de genre 1 d'une intersection lisse générique de deux quadriques. Des paramétrisations rationnelles peuvent exister dans ces configurations particulières.

Cela ne garantit pas une représentation sur le champ rationnel stocké par le noyau. Il faut distinguer rationalité géométrique, rationalité sur le champ des coefficients, et approximation certifiée. De même, des directions à coordonnées rationnelles n'ont pas toujours des normales unitaires rationnelles.

Le refus provisoire des rayons différents peut rester un choix de périmètre. Il ne faut pas l'appeler impossibilité universelle démontrée.

### Conséquence pour A/B

Je recommande A comme référence de préparation régulière, puisque la carte existe. B reste une solution à examiner pour une géométrie de jonction précise si A ne convient pas. Le choix définitif doit porter sur une construction après traitement et ses interfaces, pas sur un schéma seul.

L'interdiction d'une face entièrement singulière est une restriction de ce chantier ; D4 autorise actuellement des singularités paramétriques de bord plus larges sous preuve de validité physique. La carte donnée ici ne demande aucune relaxation de cette restriction.

Source de la table auditée : [note G3](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bad7788eeef76fed73621b9f81018f31891b6774/docs/plans/2026-12-04-vertex-junctions-design.md).

## 5. P2 : l'impossibilité locale annoncée est trop forte

Sur l'entrée exacte du test `nearly_flat_corner_cell_refuses`, le témoin joint remplace les trois quadrilatères initiaux par deux cellules au pli et cinq cellules résiduelles. Toutes les arêtes de l'enveloppe extérieure reliant les sommets successifs de l'éventail restent inchangées. Les deux rayons sur la frontière matérielle reçoivent chacun un point, comme dans une préparation ordinaire de collier.

À `λ=1/100`, les sept minima de déterminants aux coins sont

\[
\frac1{10000},\ \frac6{8125},\ \frac{99}{10000},\
\frac{99}{10000},\ \frac7{26},\ \frac{138}{625},\ \frac{594}{8125}.
\]

Ils sont tous strictement positifs. Le déterminant d'un quadrilatère bilinéaire plan est affine en ses paramètres : ces signes garantissent la positivité sur les cellules entières.

Le script vérifie exactement la simplicité des frontières, l'annulation des arêtes intérieures orientées, l'absence de recouvrement par intersections convexes, et la couverture dans les deux sens cellule par cellule. Le double de l'aire vaut `616/13` avant et après. Une extrusion positive conserve ces garanties en volume.

La note `collar_counterexample_math.md` donne les coordonnées, la connectivité et les 28 déterminants factorisés. Ceux-ci restent strictement positifs pour `0<λ<21/194`.

**Ce résultat réfute l'impossibilité pour tous les gabarits locaux.** Le code actuel fixe une connectivité résiduelle et effectue une recherche bornée ; son `BudgetExceeded` signifie qu'il n'a pas trouvé de candidat admissible. Il ne constitue pas un théorème de non-existence.

Ce témoin n'est pas un algorithme général ni un patch à copier dans `src`. Il ne garantit pas le rayon demandé, la conformité à la politique de placement actuelle, ni l'acceptation par l'assembleur NURBS sans modification. La piste générale consiste à choisir d'abord les deux cellules éditables, puis à construire la transition résiduelle dans leur voisinage déclaré, en conservant ses traces extérieures.

### La marge d'angle ne suffit pas

Des rectangles `1×ε` ont quatre angles droits et un dégagement qui tend vers zéro. Une marge d'angle ne donne donc aucune capacité métrique sans distances et longueurs.

Avec exactement deux cellules au coin, imposer à chaque angle une borne `π−δ` donne de plus `α≤2π−2δ` pour l'angle matériel total. Une marge uniforme strictement positive est incompatible avec des angles rentrants arbitrairement proches de `2π`. Il faut des bornes adaptées à la géométrie et accepter une capacité décroissante près des configurations dégénérées.

![Autre décomposition du même éventail](collar_counterexample.png)

## 6. P3 : une allocation géométrique compatible avec l'invariance

Une politique cohérente est

\[
h_e=\eta\,d_e,\qquad 0<\eta<1,
\]

où `d_e` est un dégagement physique certifié et `η` un facteur adimensionnel. Sous homothétie, `d_e` et `h_e` se multiplient par le même facteur. Ce qui change est la référence de mesure : la géométrie utile, et non une diagonale arbitraire du planificateur.

Pour une chaîne, choisir une allocation commune fondée sur le minimum certifié des dégagements pertinents. Séparer dans le rapport : limite physique, capacité du support préparé, limite de certification et limite arithmétique. Un dégagement peut être borné rationnellement sans prétendre stocker exactement une distance irrationnelle.

Une vraie garantie monotone affirme la validité pour **tout** `0<r≤R` de la famille annoncée. Elle demande une preuve sur les contraintes de profil, d'orientation et de séparation, éventuellement après factorisation des dégénérescences connues à `r=0`. Un balayage de quelques tailles détecte une régression ; il ne prouve pas cette propriété universelle. Commencer par une borne suffisante conservative ; ne pas chercher d'emblée le rayon maximal exact.

## 7. Le parent partagé est une unité de reconstruction

Dans `embedded_edge_edit`, chaque pli est actuellement reconstruit depuis le `baseline`. Le remplacement restaure des parents puis installe le nouveau résultat. Le refus des voisinages qui se chevauchent protège cette hypothèse.

Il faut définir une composante de dépendance entre arêtes et parents. Pour toute modification :

1. retrouver les opérations actives du groupe ;
2. reconstruire les parents partagés depuis la même préparation ;
3. conserver les opérations non remplacées et leurs paramètres ;
4. calculer le matériau et les éventuels recouvrements d'opérations ensemble ;
5. vérifier les traces extérieures, la couverture et le rejeu ;
6. publier atomiquement le résultat.

Le nombre et les identités des parents restent stables. Cela n'impose ni découpe persistante ni ordre indépendant des opérations si le contrat géométrique ne le prévoit pas. L'assemblage conforme ne se réduit pas à retirer le refus existant.

Source : [transaction native](https://github.com/jeffwitz/SolidCraftTrivariate/blob/bad7788eeef76fed73621b9f81018f31891b6774/src/embedded_edge_edit/mod.rs).

## 8. Plan d'action proposé

| Lot | Travail | Condition de sortie |
|---|---|---|
| 0 — contrat | Corriger la table TT/TK, les signes ajout/retrait, le domaine des coefficients et la frontière cible. Autoriser les parents partagés déclarés. | Aucun théorème d'impossibilité non établi ; géométrie attendue définie pour chaque classe |
| 1 — boucle de travail | Corriger ensemble le contrat et le test `floor_basis`. Journal incrémental du balayage, `q` avant/après, positifs par opération, remplacement obligatoire sur les témoins qualifiés. | Tests ciblés discriminants et résultat exploitable après interruption |
| 2A — collier | Généraliser la connectivité des résidus à partir de prédicats ; utiliser le témoin P2 comme contre-exemple et ajouter d'autres géométries proches. | Construction d'une classe de voisinages, frontière extérieure exacte, taille annoncée ; aucun nom de fixture dans la production |
| 2B — sommet | Partir de la carte A, raccorder son enveloppe et écrire les modifications pour K seule et T seule, puis deux chanfreins et TT convexe égal rayon. | Cartes explicites après édition, interfaces et couverture prouvées |
| 3 — transaction | Introduire la reconstruction couplée pour cette première classe démontrée. | Modifier/remplacer A conserve B ; rejeu exact ; refus atomique ; parents stables |
| 4 — mesure et extension | Dégagement physique, bornes conservatives, quatre cas presque plats, polygones obliques ; ensuite TK rentrant et rayons différents selon leur géométrie définie. | Couverture et limites publiées par classe et taille utile |
| 5 — qualification | T3 en lots reprenables et vérification SolidCraft des mêmes classes. | Résultats complets sans transformer les refus en succès |

Les lots 1, 2A et l'analyse mathématique 2B peuvent avancer en parallèle avec des responsabilités séparées. Un intégrateur coordonne les changements qui touchent les mêmes modules. Les cas synthétiques servent à vérifier une famille exprimée par des prédicats ; ils ne deviennent pas des conditions d'admission.

Les plis à extrémités obliques constituent une famille réutilisable : avec une section `X(u,v)` et des bornes axiales affines `t0(X),t1(X)`, la carte `F=X+[(1-w)t0+w*t1]d` a un Jacobien proportionnel à `J_section*(t1-t0)`. Il faut vérifier cette hauteur strictement positive. Deux plans non parallèles ne sont pas un unique cisaillement global.

### Corriger le test de fond sans affaiblir la garantie

`floor_basis` élève le degré et insère des nœuds tout en vérifiant l'identité exacte de l'application géométrique. L'ancien test exige encore une structure identique pour certains supports. Distinguer les supports explicitement enrichis, qui doivent conserver exactement leur géométrie et leur identité, des parents réellement non touchés, qui restent identiques octet pour octet. Corriger la documentation active en même temps.

### Si une construction reste impossible

L'échec doit nommer une contrainte précise : connectivité imposée, interfaces fixées, champ des coefficients, qualité minimale, support trop étroit ou géométrie cible incompatible. Selon la preuve, agrandir le voisinage déclaré pendant la préparation, ajouter des spans dans les mêmes parents, utiliser une singularité de bord permise, ou proposer une approximation certifiée. Un nouveau parent persistant exige une nécessité documentée. Ne pas répondre automatiquement par une nouvelle recette liée à une pièce.

## 9. Reproduction

Dans le dossier extrait :

```bash
python3 collar_counterexample.py
python3 verify_corner_map.py
```

Les deux commandes utilisent uniquement la bibliothèque standard. La figure peut être régénérée avec `python3 plot_collar.py` si Matplotlib est installé. Elle n'intervient dans aucune preuve.

Cette note et les témoins établissent des raisons concrètes de poursuivre le noyau trivarié. Ils ne constituent pas une qualification des nouveaux traitements. Le prochain résultat décisif est un constructeur couplé valable sur une famille géométrique explicite, avec une capacité utile mesurée et une frontière cible clairement spécifiée.
