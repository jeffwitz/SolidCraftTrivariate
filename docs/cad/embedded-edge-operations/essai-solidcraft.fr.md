# Essayer les arêtes verticales natives dans SolidCraft

Le dossier **Essai SolidCraft - aretes natives** du Bureau contient le paquet,
un profil SolidCraft dédié et des pièces prêtes à ouvrir. Le paquet a été
vérifié avec SolidCraft 0.52.0.

## Ouvrir la plaque d’essai

```bash
bash "$HOME/Bureau/Essai SolidCraft - aretes natives/Ouvrir SolidCraft - aretes natives.sh"
```

Le lanceur ouvre `Plaque rectangulaire - essai.sc`. Au premier lancement,
il crée la copie de travail à partir de `Plaque rectangulaire - source.sc`.
On peut ouvrir un autre fichier du dossier en passant son chemin au lanceur.

## Chanfreiner ou arrondir un bord du dessus

Sur la plaque rectangulaire source, ouvrir **chamfer** ou **fillet**, cliquer
sur **Select**, choisir une seule arête droite du dessus, puis appliquer
**0,25 mm**. Le noyau traite la chaîne de conception sélectionnée.

Pour arrondir ou chanfreiner tout le dessus de la plaque rectangulaire source,
ouvrir **fillet** ou **chamfer**, sélectionner
ses **quatre arêtes extérieures dans la même commande**, saisir **2 mm**, puis
cliquer sur **Run**. Les quatre raccords se rencontrent en onglet. Pour
deux chanfreins opposés de tailles différentes, sélectionner successivement
chaque arête et sa taille. Le parcours de régression applique 0,25 mm puis
2 mm sur l’arête opposée. La sélection groupée doit couvrir le contour rectangulaire complet.

Sur la plaque déjà arrondie sur le dessus, on peut ensuite sélectionner
les quatre arêtes du dessous et appliquer un chanfrein, ou sélectionner
une seule arête du dessous et lui appliquer un congé. Les deux opérations
restent dans l’historique natif après sauvegarde.

## Découper après un congé

Sur la plaque au dessus arrondi, une esquisse fermée compatible sur la face
plane peut servir à une découpe traversante native. Le fichier du Bureau
`Plaque - conge et decoupe spline native.sc` contient ce résultat. Le congé
précédent et le contour de découpe sont enregistrés dans le modèle.
Pour continuer en natif, sélectionner tous les morceaux du contour extérieur
du dessous dans **chamfer**, saisir **0,25 mm** et cliquer sur **Run**.
Le fichier `Plaque - conge decoupe spline et chanfrein.sc` contient
la suite des trois opérations, après sauvegarde et réouverture.
La lèvre d’une ouverture spline compatible accepte un congé natif. Une
poche latérale dessinée ensuite sur le corps NURBS déjà traité reste hors
du domaine de la découpe actuelle. Le refus indique l’esquisse, sa face
d’appui et la profondeur demandée. Recréer la même esquisse sur la même
face ne débloque pas cette opération.

## Reconnaître la pièce utilisée

Le plugin construit le solide entier dans le noyau trivarié. SolidCraft
affiche son enveloppe et gère la sélection et l’historique. Une pièce créée
avec la boîte standard de SolidCraft, ou modifiée ensuite par un congé, un
chanfrein ou un booléen de l’hôte, est refusée par le plugin. Pour tester
une opération native, partir de la plaque source ci-dessus. Lorsqu’une poche
ou un bossage sort du domaine du noyau, le plugin explique le refus.

## Sélectionner une arête verticale et la remplacer

1. Dans l’onglet **Sketch**, ouvrir **SolidCraft Trivariate · chamfer** dans
   le groupe **SolidCraft Trivariate**. Les deux commandes sont disponibles
   dans le menu déroulant du groupe.
2. Cliquer sur **Select**, puis sur une arête verticale extérieure. La vue
   isométrique présente une arête au premier plan. Saisir **0,25 mm**, puis
   cliquer sur **Run**.
3. Ouvrir **SolidCraft Trivariate · fillet**. Cliquer sur **Select**, puis
   choisir un des deux bords verticaux entre le chanfrein et une paroi
   d’origine. Un zoom aide à séparer les deux bords de la couture centrale
   du chanfrein. Saisir **0,25 mm**, puis cliquer sur **Run**.
4. Enregistrer sous un nouveau nom, fermer et rouvrir le fichier. Le
   traitement reste modifiable en sélectionnant un de ses bords verticaux.

Le panneau d’historique conserve l’import **Native trivariate**. Le document
contient le modèle natif et ses opérations. Le plugin réutilise le couple de
parois d’origine après un chanfrein ou un congé. Les contrôles et les nœuds
restent rattachés aux cinq volumes parents de la plaque préparée.

La copie `Plaque - conge vertical trivarié vérifié.sc` du Bureau contient
le congé vertical après remplacement du chanfrein. Le harnais rouvre le
fichier, retrouve la fonction qui porte le solide et régénère son enveloppe
à partir du volume NURBS embarqué. Cette vérification peut aussi être lancée
sur une pièce livrée avec `scripts/check_native_solidcraft_document.py`.

## Fichiers et vérifications

| Fichier | Vérification |
| --- | --- |
| `Plaque rectangulaire - source.sc` | Plaque de 40 × 40 × 12 mm créée avec **Build Recipe**. |
| `Plaque rectangulaire - traitee.sc` | Séquence sous SolidCraft avec lecture des arêtes de l’hôte et appel de la commande du plugin. Chanfrein, congé sur une autre arête, remplacement, sauvegarde et réouverture, refus à 100 mm puis nouvelle édition valide. |
| `Plaque rectangulaire - essai ruban.sc` | Deux opérations avec les vrais boutons et clics du ruban. Le chanfrein de 0,25 mm est remplacé par un congé de 0,25 mm sur le même coin. |
| `Equerre L - source.sc` | Construction de l’équerre ouverte suivie d’une sauvegarde. Volume mesuré de 4 000 mm³. Les traitements de cette pièce n’entrent pas dans la qualification du ruban. |
| `Plaque percee - profil 120 s/` | Cas de charge avec son propre paquet, son profil et son lanceur. La plaque conserve 44 volumes parents pendant la séquence. |
| `solidcraft-trivariate-0.5.0.zip` | Paquet réinstallable avec **Preferences → Plugins → Install plugin…**. Le lanceur l’installe dans le profil dédié. |

Le dossier `Validation` contient les captures du ruban, les deux opérations
enregistrées et le rapport chiffré du scénario. SolidCraft signale des
réorientations de boucles à l’import STEP. Les volumes mesurés ont été
comparés à des expressions analytiques. Le parcours de remplacement concerne les
arêtes verticales. L’essai du bord droit du dessus utilise la plaque source
et le constructeur historique de bord de face du noyau. Les jonctions et
le calcul mécanique ont leurs propres conditions de validation.

## Ouvrir la plaque percée dans son profil dédié

```bash
bash "$HOME/Bureau/Essai SolidCraft - aretes natives/Plaque percee - profil 120 s/Ouvrir la plaque percee.sh"
```

Le profil et le paquet de cette plaque autorisent jusqu’à 120 secondes de
calcul par opération du plugin. Le paquet standard et le profil de la
plaque rectangulaire gardent leur plafond de 30 secondes. La version
précédente du composant a dépassé le plafond standard dès le premier
chanfrein de la plaque percée. Le scénario de la plaque percée a été
qualifié dans le profil à 120 secondes.
