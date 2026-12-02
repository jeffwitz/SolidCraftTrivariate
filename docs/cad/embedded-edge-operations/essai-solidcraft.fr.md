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

## Sélectionner une arête et la remplacer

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
comparés à des expressions analytiques. La qualification concerne les
arêtes d’extrusion sélectionnées. Les bords de dessus, les jonctions et le
calcul mécanique relèvent de validations distinctes.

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
