[English](README.md) · **Français québécois**

![PROJET H.U.M.A.N, version 0.8888. High Utility Molecular Affinity Nexus. Humanity’s Last Disease.](docs/_static/program-name.png)

[Installation](#programmes-dinstallation-et-lanceurs) · [Utilisation](#utilisation) · [Configuration requise](#configuration-requise) · [Licences et références](#licences-et-références-des-outils-de-criblage) · [Citer le projet](#comment-citer-le-projet) · [Code de conduite](#code-de-conduite-du-contributor-covenant-30)

![Onglets de l’espace de travail de Game UI et structure en rotation dans le visualiseur moléculaire](assets/readme/game-ui.webp)

## Programmes d’installation et lanceurs

| Système d’exploitation | Fichier d’installation ou de démarrage | Fonction |
| --- | --- | --- |
| 🪟 Windows | `Install of Humanity's Last Disease.cmd` | Installation complète avec WSL |
| 🐧 Linux | `Install of Humanity's Last Disease.sh` | Installation native complète |
| 🍎 macOS | `Install of Humanity's Last Disease.command` | Installation de Game UI et des outils de visualisation locale |
| 📱 Android | [APK H.U.M.A.N](https://raw.githubusercontent.com/AiCanada/Humanitys-Last-Disease/main/Cell/android/HUMAN-Cell.apk) | Application Android en plein écran |
| 📱 Android (miroir dans le navigateur) | [Configuration de Shared Cell](Cell/README.md#shared-game-ui-on-4177) | Accès à Game UI dans le navigateur du téléphone |
| 📱 Android / iOS (compatibilité) | [`Cell/Start-Cell.ps1`](Cell/Start-Cell.ps1) | Accès à distance et contrôle du programme |

**Installation complète sous Windows** — Extrayez tout le contenu de l’archive du projet. Dans le dossier
racine, double-cliquez sur [Install of Humanity's Last Disease.cmd](Install%20of%20Humanity%27s%20Last%20Disease.cmd).
Laissez ce fichier dans le dossier du projet. Si Windows vous demande de redémarrer
l’ordinateur, terminez la configuration d’Ubuntu après le redémarrage, puis exécutez
le fichier de nouveau. Pour lancer Game UI, ouvrez **Human** sur le bureau ou dans
le menu Démarrer.

**Installation complète sous Linux** — Ouvrez un terminal dans le dossier racine du projet
et exécutez `bash "Install of Humanity's Last Disease.sh"`. Ajoutez `--dry-run` pour
prévisualiser les étapes de l’installation. Le [lanceur Linux](Install%20of%20Humanity%27s%20Last%20Disease.sh) utilise le même
script d’installation que Windows sous WSL.

**Installation sous macOS** — Extrayez tout le contenu de l’archive du projet. Dans Terminal, placez-vous
dans le dossier racine du projet et exécutez `bash "Install of Humanity's Last Disease.command"`.
Le [lanceur pour Mac](Install%20of%20Humanity%27s%20Last%20Disease.command) prend en charge
les Mac dotés d’une puce Apple ou d’un processeur Intel. Sur le bureau, double-cliquez
sur **Human.command** pour ouvrir l’interface.

**Application Android** — [Téléchargez l’APK portable](https://raw.githubusercontent.com/AiCanada/Humanitys-Last-Disease/main/Cell/android/HUMAN-Cell.apk) et suivez le [guide d’installation Android](Cell/android/README.md). L’application se connecte à Game UI sur l’ordinateur et utilise son processeur graphique pour la génération.

**Miroir dans le navigateur** — Suivez la [configuration de Shared Cell](Cell/README.md#shared-game-ui-on-4177) pour vous connecter avec Tailscale et ouvrir l’adresse du miroir dans le navigateur Android. Le [client Cell de compatibilité](Cell/README.md#compatibility-client-on-8765) prend aussi en charge Android et iOS.

**Installations existantes** — Utilisez le même programme d’installation pour vérifier
ou mettre à jour les paquets Python. Fermez le programme avant la mise à jour.

Sur les Mac à processeur Intel, le programme d’installation omet le paquet facultatif
RDKit. La génération locale avec CUDA nécessite l’installation pour Windows ou Linux.

[Jeux de données et poids des modèles sur Hugging Face](https://huggingface.co/datasets/AICanada/humanitys_last_disease/tree/main) · [Options d’installation et prérequis](docs/installation.rst)

## Présentation du projet

**Version préliminaire et expérimentale**

Le projet s’inscrit dans la démarche e/acc. Il vise à simplifier le passage de la
modélisation informatique au travail en laboratoire et à contribuer à l’élaboration de normes.

- Vos idées et vos commentaires sont les bienvenus.
- Sur un ordinateur portable équipé d’un processeur graphique NVIDIA 4060, la génération
  prend de 5 à 10 minutes selon le nombre de résidus.

**Le logiciel n’a fait l’objet d’aucune validation médicale.** Il est fourni sans
garantie. Les responsables du projet déclinent toute responsabilité. Vous l’utilisez
à vos propres risques.

## Utilisation

### Recherche sur une maladie ou sur le vieillissement

Pour étudier le vieillissement, cliquez sur **Recherche sur la prolongation de la vie et la longévité**
à la première page. Le programme recherche des structures expérimentales pour six
protéines humaines, puis ouvre le sélecteur de structures habituel. Consultez le
[guide de recherche sur la longévité](docs/disease-longevity-search.md).

Pour étudier une maladie, choisissez **Maladie** comme point de départ. Confirmez
la maladie, puis choisissez la voie biologique à étudier. Vous pouvez préciser les
éléments suivants dans votre recherche.

- La maladie
- La voie biologique pertinente
- Le mécanisme thérapeutique envisagé
- La protéine ou le gène cible (facultatif)

Le programme recherche les cibles biologiques et les classe par ordre de pertinence
à la page de sélection des structures. Une même maladie peut faire
intervenir plusieurs voies, protéines et mécanismes. Par exemple, une protéine qui
contribue à la progression d’une maladie peut être différente de celle qui en
déclenche l’apparition.

Le programme affiche le nombre total de structures sélectionnées en lien avec la
maladie et classe les résultats de la recherche dans huit bases de données.
Il consulte UniProt, NCBI Gene, STRING, IntAct, Human Protein Atlas, PRIDE,
PeptideAtlas et Therapeutic Target Database.

Le grand modèle de langage (LLM) ajoute à la liste les autres structures qu’il
repère. L’agent classe ensuite chaque structure selon son potentiel de liaison.

### Sélection des criblages

Pour un candidat dont la génération est terminée, le sélecteur recommande des méthodes
installées en fonction des données d’entrée, des ressources disponibles pour les modèles
et de la charge de calcul prévue. Choisissez les méthodes une à une ou sélectionnez tous
les criblages installés. Les résultats indiquent pourquoi certaines méthodes ont été
omises.

Les clients MCP peuvent consulter les recommandations et les références du catalogue
avec `plan_screening`, puis utiliser `run_selected_screens` avec `save_history` pour
conserver un relevé de l’exécution. La commande `read_screening_history` permet de
rouvrir le dernier résultat enregistré pour chaque méthode du catalogue. Pour CellGemma,
elle indique aussi la provenance des données témoins et du point de contrôle du modèle.

[Guide de sélection des criblages](docs/reference/screen-inputs.md#choose-scientific-screens-for-a-finished-candidate) · [Outils MCP](reports/01-mcp-integration-layer.md#mcp-tools)

Le sélecteur propose **79 criblages actifs**. Sur les [33 criblages autonomes retirés](src/rfproteina/disease/screen_retirement.py),
24 l’ont été lors de la dernière révision.

### Affichage et comparaison des structures

Les résultats s’ouvrent en mode **Rubans**. Les rubans magenta représentent les hélices.
Les flèches bleues indiquent les brins des feuillets et les minces tubes gris représentent les pelotes.
Pour voir les détails, choisissez **Rubans et atomes** ou **Atomes**. Utilisez
**Rôle de la structure** pour distinguer les partenaires ou **Plein écran** pour
agrandir une vue. L’aperçu comporte aussi la case **Afficher les rubans des protéines**.

Pour comparer les téléchargements, choisissez **Afficher toutes les structures**.
Jusqu’à six vues restent interactives. Sur une image fixe, choisissez **Activer la vue 3D**
pour rétablir le point de vue et les sélections. L’option **Une seule structure**
garde la dernière vue active à l’écran.

### Confirmation de l’inférence

Sur chaque fiche, le champ **Générations par structure** se trouve sous les identifiants
de la structure et de la chaîne. La même valeur s’applique à toute l’exécution. Si vous
modifiez un champ, les autres se mettent à jour automatiquement. Pour conserver tous
les téléchargements sans lancer l’inférence, entrez **0** et choisissez **Continuer**.
Si la valeur est positive, **Continuer** lance l’exécution.

Chaque fiche explique la recommandation en cours ou la raison pour laquelle le
traitement par lot exclut la structure. L’option **Générer sans points chauds**
reste au-dessus du visualiseur, à côté de **Afficher les rubans des protéines**
lorsque les rubans sont disponibles.

### Modification des recommandations

Cliquez sur **Sélectionner les points chauds recommandés** pour sélectionner les sites
déjà repérés dans l’ensemble des fiches. L’option **Désélectionner les points chauds recommandés**
annule cette sélection collective et conserve vos choix manuels. Cliquez de nouveau
sur le bouton de sélection pour inclure les recommandations reçues entre-temps.

Lorsqu’une recommandation est disponible, vous pouvez aussi sélectionner ou
désélectionner le site sur sa fiche. L’option **Modifier les emplacements recommandés en 3D**
transfère le site dans le brouillon de la fiche si le programme a pu en repérer tous
les atomes. Cliquez sur un atome pour l’ajouter ou le retirer. Vous pouvez aussi utiliser
**Effacer la sélection d’atomes** et **Annuler**. Pour appliquer le brouillon, cochez
**Utiliser les atomes sélectionnés pour cette structure**.

**Sélection manuelle des points chauds** — Utilisez **Ajouter ou définir un point chaud**
pour ajouter l’atome ou la région que vous examinez à votre brouillon. Le navigateur
enregistre vos sélections manuelles localement. Lorsque vous rouvrez la même structure
sur le même site, vous pouvez revoir vos choix. La case **Utiliser les atomes sélectionnés pour cette structure**
est alors décochée.

Examinez un résidu pour savoir si l’attribution de sa structure secondaire provient
du fichier ou d’une estimation de P-SEA. Le ruban s’interrompt là où des coordonnées
manquent. Les régions sans attribution exploitable restent visibles sous forme d’atomes.

**Résultat attendu** — Le programme propose des liants pour la cible étudiée afin de
repérer les candidats prometteurs pour une validation expérimentale et, éventuellement,
la mise au point de traitements.

### Assistants et accès à distance

Un serveur MCP (*Model Context Protocol*) est un programme léger qui permet aux
assistants et aux agents d’intelligence artificielle (IA), comme Claude, Cursor ou un
modèle de langage personnalisé, de se connecter de façon sécurisée à des outils
externes, à des sources de données et à des flux de travail.

Pour obtenir de l’aide ou des conseils supplémentaires, ouvrez un terminal dans le
dossier où vous avez téléchargé et lancé le programme. Vous pouvez y connecter
Claude ou un assistant de xAI ou d’OpenAI. Vous pouvez aussi afficher et contrôler
le programme à distance sur un téléphone Android ou un iPhone.

## Configuration requise

- Linux x86_64, Python 3.12 et un processeur graphique NVIDIA 4060 doté d’un pilote
  compatible avec CUDA 13. Des conteneurs pour CUDA 12 ou pour le processeur central
  (CPU) seulement sont aussi offerts.
- Consultez le [tableau du matériel pris en charge](https://rfd4-proteina.org/latest/installation.html#supported-hardware) pour connaître les processeurs
  graphiques testés. Utilisez `nvidia-smi` pour vérifier le vôtre.

## Principales fonctionnalités

- **Un modèle pour plusieurs tâches** — Conception de monomères, de liants de protéines
  ou d’ADN, d’anticorps, de nanoanticorps, d’enzymes, de structures de soutien autour
  de motifs et de poches de liaison pour les petites molécules.
- **Contraintes de conception** — Un fichier CIF annoté ou une description textuelle
  en YAML permet de préciser les motifs fixes, les points chauds, le degré
  d’enfouissement, les liaisons hydrogène et d’autres paramètres. Le format YAML
  est le moyen le plus rapide de commencer.
- **Liants et structures de soutien** — Définissez les contraintes dans un fichier CIF
  annoté ou une spécification de conception en YAML. Consultez le guide
  [Exécution du modèle](https://rfd4-proteina.org/latest/how-to/run-the-model.html).
- **Recherche guidée par les récompenses** — Choisissez une configuration de recherche
  `inference_experiment` pour explorer différentes branches et éliminer des candidats
  selon l’évaluation d’un oracle. Consultez le guide [Recherche guidée par les récompenses](https://rfd4-proteina.org/latest/how-to/search.html).
- **Diffusion partielle** — Réintroduisez du bruit dans une structure existante pour
  l’affiner. Consultez le guide [Diffusion partielle](https://rfd4-proteina.org/latest/how-to/partial-diffusion.html).
- **Évaluation et repliement** — Exécutez `rfd4-evaluate` sur les structures générées.
  Consultez le guide [Évaluation et repliement](https://rfd4-proteina.org/latest/how-to/evaluate-with-metrics.html).
- **Moteurs d’inférence** — Le paramètre `inference_backend=` offre le choix entre
  `native` (par défaut, en mode compilé ou immédiat) et `bioir`. Consultez le guide
  [Moteurs d’inférence](https://rfd4-proteina.org/latest/how-to/advanced/backends.html).

## Licences et références des outils de criblage

Après la génération, les criblages exécutent des logiciels tiers, lisent des résultats
produits ailleurs ou consultent des mesures dans des jeux de données de référence.
Lorsque vous présentez un résultat, citez la méthode qui l’a produit et indiquez la
version de chaque modèle et de chaque jeu de données utilisé. La bibliographie inclut
les criblages retirés pour qu’on puisse aussi retrouver la méthode utilisée dans les
rapports antérieurs.

Vous pouvez retrouver une méthode dans l’une des cinq sections suivantes.

- [Méthodes de criblage du catalogue](#méthodes-de-criblage-du-catalogue)
- [Structures protéiques et anticorps](#structures-protéiques-et-anticorps)
- [Repliement et dynamique conformationnelle](#repliement-et-dynamique-conformationnelle)
- [Petites molécules et essais](#petites-molécules-et-essais)
- [Données de référence](#données-de-référence)

Chaque entrée précise la ressource à laquelle les conditions s’appliquent.
Le [guide de criblage](docs/screening-implementation-handoff.md) décrit les méthodes et les seuils. Le [guide d’installation](docs/installation.rst)
présente les options d’installation. Le dossier [`configs/metrics/`](configs/metrics/) contient les
fiches lisibles par machine de chaque criblage.

### Outils installés et mis à l’essai

| Outil | Version | Licence | Rôle dans les criblages |
| --- | --- | --- | --- |
| [ANARCII](https://github.com/oxpig/ANARCII) | 2.0.8 | BSD-3-Clause | Numérotation IMGT commune aux outils d’analyse des anticorps. Le criblage autonome a été retiré. |
| [DeepSP](https://github.com/Lailabcode/DeepSP) | Poids publiés | MIT | Ancien criblage autonome fondé sur 30 descripteurs spatiaux d’agrégation et de charge calculés à partir de la séquence. |
| [DeepViscosity](https://github.com/Lailabcode/DeepViscosity) | Ensemble de 102 modèles | MIT | Ancien criblage autonome qui classait la viscosité à 150 mg/mL (≤ 20 cP ou > 20 cP). |
| [CrossAbSense](https://huggingface.co/SimonCrouzet/CrossAbSense) | v0.9 | Apache-2.0 pour le code et les têtes de prédiction de CrossAbSense | Oracles pour la HIC, la polyréactivité, l’AC-SINS, la Tm2 et le titre. Les conditions propres aux encodeurs externes et aux données d’entraînement GDPa1 figurent plus bas. |
| [CellGemma E4B (Google DeepMind)](https://huggingface.co/google/cellgemma-e4b) | Point de contrôle `6212145` | [Apache-2.0](https://gemma.ai/resources/apache-2/) (poids du modèle) | Prédit quels gènes réagissent plus ou moins fortement à une perturbation que la moyenne du jeu de données sélectionné. |
| [promb](https://github.com/MSDLLCPapers/promb) | 1.0.2 | MIT | Ensemble de peptides de neuf résidus d’OASis utilisé pour calculer le score de ressemblance aux anticorps humains. |
| [AbLang-2](https://github.com/oxpig/AbLang2) | 0.2.1 | BSD-3-Clause | Ancien criblage des anticorps par pseudo-log-vraisemblance. |
| [MHCflurry](https://github.com/openvax/mhcflurry) | 2.3.30 | Apache-2.0 | Présentation par le CMH de classe I. Environnement virtuel distinct dans `DATA_PATH/mhcflurry`. |
| [DockQ](https://github.com/bjornwallner/DockQ) | 2.1.3 | MIT | Qualité de l’interface par rapport à une référence. Environnement virtuel distinct dans `DATA_PATH/dockq`. |
| [ProLIF](https://github.com/chemosim-lab/ProLIF) | 2.1.0 | Apache-2.0 | Empreintes des interactions protéine-ligand, classées par type. L’analyse autonome a été retirée. |
| [RDKit](https://pypi.org/project/rdkit/) | 2025.9.6 | BSD-3-Clause | Outils de chimio-informatique pour l’ensemble des criblages de ligands. |
| [PoseBusters](https://github.com/maabuu/posebusters) | 0.6.5 | MIT | Vérification de la validité des poses. |
| [ADMET-AI](https://github.com/swansonk14/admet_ai) | 2.0.1 | MIT | Sept des dix axes de l’évaluation de l’innocuité des ligands. |
| [Chemprop](https://pypi.org/project/chemprop/) | 2.3.1 | MIT | Réseau D-MPNN d’ADMET-AI et outil de partitionnement équilibré selon le squelette moléculaire. |
| [ThermoMPNN](https://github.com/Kuhlman-Lab/ThermoMPNN) | Révision `370f76e` | MIT | Calcul du ΔΔG des mutations ponctuelles. |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) | Révision `6b89b5c` | MIT | Recherche de liaisons hors cible dans le protéome par alignement. |
| [Commec](https://github.com/ibbis-bio/common-mechanism) | 2.1.0 | MIT | Criblage de biosûreté. Environnement virtuel distinct dans `DATA_PATH/commec`. |
| [biotite](https://pypi.org/project/biotite/) | 1.6.0 | BSD-3-Clause | Lecture des structures pour les criblages des interfaces et des poses. |

Les modules facultatifs `deepsp`, `deepviscosity` et `ligand-regressor` ajoutent
`h5py` 3.16.0, `joblib` 1.6.0 et `scikit-learn` 1.9.1, tous sous licence BSD-3-Clause.

**Quelle licence retenir pour PoseBusters?** Sur PyPI, la catégorie indiquée est
`License :: OSI Approved :: BSD License`. Le fichier `LICENSE` inclus dans le paquet
*wheel* installé (version 0.6.5) contient toutefois la licence MIT et la mention
« Copyright (c) 2025 Martin Buttenschoen ». Le tableau indique donc la licence MIT,
celle qui accompagne le code.

**Dépendance indirecte sous licence copyleft** — ProLIF est sous licence Apache-2.0
et dépend de MDAnalysis. Les métadonnées de `MDAnalysis` 2.11.0 indiquent la licence
**LGPL-3.0-or-later**. L’installation du module facultatif `prolif` ajoute donc
une bibliothèque sous licence LGPL à l’environnement. Le criblage distinct par
empreinte géométrique fonctionne sans ProLIF.

Le 10 novembre 2024, la licence du logiciel principal de MMseqs2 est passée de
GPL-3.0 à MIT. La révision utilisée ici est sous licence MIT. Pour les exécutions
antérieures, vérifiez la licence de la révision qui a produit les résultats.
[Licence de la révision utilisée](https://github.com/soedinglab/MMseqs2/blob/6b89b5ca0e0135b6a41fce80add4d17c3f586fb7/LICENSE.md) · [Révision qui a modifié la licence](https://github.com/soedinglab/MMseqs2/commit/fc28a05e528ec5f745296dbc1ffb28d51784c3fa)

### Méthodes de criblage du catalogue

Le point de contrôle de CellGemma figure dans le tableau précédent. Lorsqu’un criblage
lit un résultat externe, indiquez la version du logiciel consignée par la personne qui
a produit le fichier.

| Méthode | Élément utilisé par le criblage | Licence ou conditions d’utilisation des données | Référence |
| --- | --- | --- | --- |
| ChEMBL Structure Pipeline | Vérificateur de structures | [MIT pour le logiciel](https://github.com/chembl/ChEMBL_Structure_Pipeline) | [Bento et coll., 2020](https://doi.org/10.1186/s13321-020-00456-1) |
| copairs | Recherche des profils de réplicats | [BSD-3-Clause](https://github.com/cytomining/copairs) | [Kalinin et coll., 2025](https://doi.org/10.1038/s41467-025-60306-2) |
| Thunor Core | Analyse de la prolifération cellulaire | [GPL-3.0](https://github.com/alubbock/thunor) | [Lubbock et coll., 2021](https://doi.org/10.1093/nar/gkab424) |
| EPA pybmds | Ajustement de la courbe pour estimer la dose repère | [MIT](https://github.com/USEPA/BMDS) | Indiquez les versions de pybmds et de bmdscore ainsi que la date d’exécution. [Consignes de citation de l’EPA](https://www.epa.gov/bmds/citing-bmds-results) |
| DSSP 4 | Attribution de la structure secondaire par `mkdssp` | [BSD-2-Clause](https://github.com/PDB-REDO/dssp) | [Kabsch et Sander, 1983](https://doi.org/10.1002/bip.360221211) et [Hekkelman et coll., 2025](https://doi.org/10.1002/pro.70208) |
| US-align | Alignement structural sur une référence | [Autorisations et avis exigés par le projet d’origine](https://github.com/pylelab/USalign/blob/master/LICENSE) | [Zhang et coll., 2022](https://doi.org/10.1038/s41592-022-01585-1). Le projet d’origine fournit d’autres références pour les autres modes. |
| tcplfit2 | Ajustement de la courbe concentration-réponse fourni | [MIT avec le fichier LICENSE du paquet](https://cran.r-project.org/web/packages/tcplfit2/index.html) | [Version publiée de tcplfit2](https://doi.org/10.32614/CRAN.package.tcplfit2) |
| PKNCA | Analyse pharmacocinétique fournie | [AGPL-3 pour le paquet R](https://cran.r-project.org/web/packages/PKNCA/index.html) | [Denney, Duvvuri et Buckeridge, 2015](https://cran.r-project.org/web/packages/PKNCA/citation.html) |
| msbuddy | Classement des formules moléculaires fourni | [Apache-2.0 pour le logiciel](https://github.com/Philipbear/msbuddy). Indiquez toute référence spectrale fournie séparément. | [Xing et coll., 2023](https://doi.org/10.1038/s41592-023-01850-x) |
| Solubilité selon l’étude ADME de Biogen | Mesures de l’étude fournies dans `ADME_public_set_3521.csv` | Le dépôt de la [distribution d’origine](https://github.com/molecularinformatics/Computational-ADME) est sous licence MIT. Précisez la version des données utilisée. | [Fang et coll., 2023](https://doi.org/10.1021/acs.jcim.3c00160) |
| Interférences mesurées dans les essais Tox21 | Résultats déposés des essais de contre-criblage | Mentionnez Tox21/NCATS et chaque identifiant PubChem BioAssay utilisé. [Conditions de dépôt de PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/downloads) | [Borrel et coll., 2020](https://pubmed.ncbi.nlm.nih.gov/32132587/) |

### Structures protéiques et anticorps

| Outil ou donnée d’entrée | Licence et portée | Références à citer dans les résultats |
| --- | --- | --- |
| Biotite, P-SEA et lDDT | Le code de Biotite sous licence BSD-3-Clause fournit les fonctions utilisées ici pour attribuer la structure secondaire avec P-SEA et calculer le lDDT sur tous les atomes. [Licence de Biotite](https://github.com/biotite-dev/biotite/blob/main/LICENSE.rst) | Biotite demande de citer [Kunzmann et Hamacher (2018)](https://doi.org/10.1186/s12859-018-2367-z) et [Kunzmann et coll. (2023)](https://doi.org/10.1186/s12859-023-05345-6). Pour chaque score présenté, citez aussi la méthode correspondante, soit [P-SEA, Labesse et coll. (1997)](https://doi.org/10.1093/bioinformatics/13.3.291) ou [lDDT, Mariani et coll. (2013)](https://doi.org/10.1093/bioinformatics/btt473). |
| Classificateur CATH de GearNet | Cet adaptateur reprend l’architecture de NVIDIA Proteina et charge le point de contrôle de son classificateur fondé uniquement sur les atomes Cα. NVIDIA distribue le code, les poids et les fichiers auxiliaires de Proteina sous une licence de recherche et d’évaluation à des fins non commerciales qui impose des conditions de redistribution. [Version de Proteina](https://github.com/NVIDIA-BioNeMo/proteina#license) · [Licence de NVIDIA](https://github.com/NVIDIA-BioNeMo/proteina/blob/main/LICENSE) | [Zhang et coll., *Protein Representation Learning by Geometric Structure Pretraining*, ICLR 2023](https://arxiv.org/abs/2203.06125). Indiquez la [source du point de contrôle de Proteina](https://github.com/NVIDIA-BioNeMo/proteina) et la [version de CATH](https://doi.org/10.1093/nar/gkae1087). |
| Aggrescan3D autonome (retiré) | Les auteurs distribuent le paquet autonome A3D sous licence MIT. Cette entrée porte sur le score statique fondé sur la structure. [Déclaration des auteurs sur le logiciel et la licence](https://doi.org/10.1093/bioinformatics/btz143) | [Kuriata et coll., *Aggrescan3D standalone package for structure-based prediction of protein aggregation properties* (2019)](https://doi.org/10.1093/bioinformatics/btz143). |
| MolProbity avec CCTBX 2025.11 | La licence de CCTBX autorise la redistribution sous certaines conditions et comporte un paragraphe distinct sur les améliorations apportées par des tiers. Les distributions de référence Top8000 du laboratoire Richardson sont sous licence CC BY 4.0. L’archive de données chimiques installée comprend aussi des dictionnaires de composants et de monomères assortis de leurs propres avis. [Licence de cette version de CCTBX](https://github.com/cctbx/cctbx_project/blob/v2025.11/LICENSE.txt) · [Données de référence et attribution](https://github.com/rlabduke/reference_data) | Citez [Williams et coll. (2018)](https://doi.org/10.1002/pro.3330) pour la validation et la référence de Ramachandran, puis [Hintze et coll. (2016)](https://doi.org/10.1002/prot.25039) pour la référence des rotamères. Pour les résultats sur les contacts entre tous les atomes et le placement des hydrogènes, citez les méthodes [Probe](https://doi.org/10.1006/jmbi.1998.2400) et [Reduce](https://doi.org/10.1006/jmbi.1998.2401) indiquées par les auteurs des données. |
| P2Rank 2.5.1 (criblage autonome retiré) | Le logiciel P2Rank est sous licence MIT. [Licence de cette version](https://github.com/rdk/p2rank/blob/2.5.1/LICENSE.txt) | [Krivák et Hoksza, P2Rank (2018)](https://doi.org/10.1186/s13321-018-0285-8). |
| PROPKA 3.5.1 (criblage autonome retiré) | La version retenue du paquet Python PROPKA indique la licence LGPL v2.1. [Métadonnées du paquet](https://pypi.org/project/propka/3.5.1/) | [Olsson et coll., méthode de calcul du pKa des protéines (2011)](https://doi.org/10.1021/ct100578z) et [Søndergaard et coll., ligands et couplage (2011)](https://doi.org/10.1021/ct200133y). |
| Affinité protéine-protéine avec PRODIGY (criblage retiré) | La licence Apache-2.0 s’applique au logiciel PRODIGY. [Licence et consignes de citation du projet d’origine](https://github.com/haddocking/prodigy) | [Vangone et Bonvin, prédicteur fondé sur les contacts (2015)](https://doi.org/10.7554/eLife.07454), [Xue et coll., logiciel PRODIGY (2016)](https://doi.org/10.1093/bioinformatics/btw514) et [Kastritis et coll., propriétés des surfaces sans interaction (2014)](https://doi.org/10.1016/j.jmb.2014.04.017). |
| Criblage des anticorps à chaînes appariées avec DELPHI | La licence MIT s’applique au logiciel de l’IPI et à la version 4 qui contient le point de contrôle PSR utilisé ici. Selon la documentation de cette version, les données d’entraînement PSR de l’IPI sont propriétaires. [Logiciel](https://github.com/proteininnovation/delphi) · [Conditions d’utilisation du point de contrôle v4](https://zenodo.org/records/21823887) | [Prépublication sur la plateforme DELPHI (2026)](https://doi.org/10.64898/2026.09.16.750421) et [version 4 du modèle DELPHI de l’IPI](https://doi.org/10.5281/zenodo.21823887). |
| CrossAbSense v0.9 et ses encodeurs | Le code et les têtes de prédiction de CrossAbSense sont sous licence Apache-2.0. Biohub distribue les poids des encodeurs ESM-C 300M et 6B sous licence MIT. Pour l’encodeur ProtT5 XL UniRef50 utilisé par les têtes AC-SINS et Tm2, les auteurs de ProtTrans indiquent la licence AFL-3.0 pour les modèles préentraînés et MIT pour le logiciel. [Fiche du modèle CrossAbSense](https://huggingface.co/SimonCrouzet/CrossAbSense) · [Conditions de Biohub pour ESM-C](https://biohub.ai/esm/protein/get-started) · [Conditions applicables aux modèles et au code de ProtTrans](https://github.com/agemagician/ProtTrans#-license) | Citez [Crouzet, CrossAbSense (2026)](https://openreview.net/forum?id=UPUoa6mcdZ) et les encodeurs ayant produit le résultat présenté. Citez [l’équipe d’EvolutionaryScale, logiciel ESM (2024)](https://doi.org/10.5281/zenodo.14219303) et, s’il y a lieu, [Elnaggar et coll., ProtTrans](https://doi.org/10.1109/TPAMI.2021.3095381). |
| ABodyBuilder2 d’ImmuneBuilder et ANARCI | Les poids d’origine d’ABodyBuilder2 sont publiés sous licence CC BY 4.0. Le logiciel ImmuneBuilder et l’ancien outil de numérotation ANARCI d’Oxford utilisé par cet oracle sont chacun sous licence BSD-3-Clause. [Poids](https://zenodo.org/records/7258553) · [Licence d’ImmuneBuilder](https://github.com/oxpig/ImmuneBuilder/blob/main/LICENSE) · [Dépôt d’ANARCI](https://github.com/oxpig/ANARCI) | [Abanades et coll., ImmuneBuilder (2023)](https://doi.org/10.1038/s42003-023-04927-7) et [Dunbar et Deane, ANARCI (2016)](https://doi.org/10.1093/bioinformatics/btv552). |
| Étude de référence d’ImmuScope | Ce criblage présente les résultats comparatifs publiés pour des cohortes entières. L’article est sous licence CC BY 4.0, sous réserve des exceptions mentionnées dans les crédits de chaque élément. [Article et conditions de réutilisation](https://doi.org/10.1038/s42256-025-01073-z) | [Shen et coll., ImmuScope (2025)](https://doi.org/10.1038/s42256-025-01073-z). Précisez la figure et la cohorte de référence d’où provient la valeur présentée. |

### Repliement et dynamique conformationnelle

Une fois la génération terminée, H.U.M.A.N sélectionne par défaut ESMFold2, Boltz-2
avec alignement multiple de séquences (MSA) et OpenDDE pour les complexes compatibles
dont le liant est une protéine ou un peptide. Pour chaque criblage, le sélecteur
vérifie l’environnement d’exécution local et les données d’alignement.
[Criblage des liants après la génération](docs/how-to/refolding.md#human-post-generation-binder-screens)

| Modèle | Licence et portée | Références à citer dans les résultats |
| --- | --- | --- |
| AlphaFold 2 | Le code est sous licence Apache-2.0 et les paramètres du modèle, sous licence CC BY 4.0. [Version de DeepMind et consignes d’attribution](https://github.com/google-deepmind/alphafold#licence-and-disclaimer) | [Jumper et coll., AlphaFold (2021)](https://doi.org/10.1038/s41586-021-03819-2). Ajoutez [Evans et coll., AlphaFold-Multimer](https://doi.org/10.1101/2021.10.04.463034) pour les prédictions de multimères. |
| AlphaFold 3 | Depuis la version 3.0.3, DeepMind distribue le code source sous licence Apache-2.0. Les conditions distinctes visant les paramètres du modèle limitent l’utilisation des paramètres de Google et des résultats obtenus à certains usages non commerciaux. Le service hébergé AlphaFold Server a ses propres conditions. [Code source v3.0.3](https://github.com/google-deepmind/alphafold3/releases/tag/v3.0.3) · [Paramètres](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md) · [Résultats](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md) · [Serveur](https://www.gstatic.com/alphafoldserver/app/app/routes/terms_text/AlphaFold-Server-Additional-Terms-of-Service.pdf) | [Abramson et coll., AlphaFold 3 (2024)](https://doi.org/10.1038/s41586-024-07487-w). Indiquez la version des paramètres utilisés localement ou le serveur qui a fourni la prédiction. |
| OpenFold3 | Les paramètres d’OpenFold3 adaptés et distribués pour l’oracle de ce projet sont sous licence Apache-2.0. Certains composants du conteneur fourni ont leurs propres licences. Consignez la provenance du point de contrôle et les détails de sa conversion pour chaque exécution. [Fiche du modèle fournie par le distributeur](https://huggingface.co/nvidia/RFD4-Proteina) · [Projet OpenFold3 d’origine](https://github.com/aqlaboratory/openfold-3) | Pour OpenFold3-preview, les auteurs demandent de citer [The OpenFold3 Team, OpenFold3-preview](https://doi.org/10.5281/zenodo.19001000) et [l’article sur AlphaFold 3](https://doi.org/10.1038/s41586-024-07487-w). |
| Boltz-2 | Les auteurs distribuent le code et les poids sous licence MIT. [Projet Boltz d’origine](https://github.com/jwohlwend/boltz) | [Passaro et coll., Boltz-2 (2025)](https://doi.org/10.1101/2025.06.14.659707). |
| Chai-1 | Les auteurs distribuent le code et les poids sous licence Apache-2.0. [Conditions et référence de Chai-1](https://github.com/chaidiscovery/chai-lab) | [Chai Discovery, Chai-1 (2024)](https://doi.org/10.1101/2024.10.10.615955). |
| ConfRover / RBase | Le manifeste de la copie intégrée de RBase indique la licence Apache-2.0 pour le code et les poids du projet et précise la source de chaque point de contrôle. ByteDance distribue aussi le code et les poids de ConfRover sous licence Apache-2.0. Le fichier NOTICE de RBase recense le code tiers inclus et les modifications apportées. Les paramètres de repliement fournis séparément conservent leurs propres conditions. [Manifeste de RBase](screening%20subpackage/confrover/manifest.toml) · [Avis de RBase](screening%20subpackage/confrover/NOTICE) · [Projet ConfRover d’origine](https://github.com/ByteDance-Seed/ConfRover) | [Shen et coll., *Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression*, NeurIPS 2025](https://proceedings.neurips.cc/paper_files/paper/2025/hash/9e1b570c9f8df9ea884b3307e86a7810-Abstract-Conference.html). Précisez les versions de RBase et des points de contrôle utilisés. |

### Petites molécules et essais

| Outil ou modèle | Ressource et licence | Références à citer pour le criblage |
| --- | --- | --- |
| AutoDock Vina | L’ancien criblage à pose fixe utilisait Vina 1.2.7. [Apache-2.0](https://github.com/forlilab/AutoDock-Vina/blob/develop/LICENSE). | L’équipe de Vina demande de citer la méthode d’origine de [Trott et Olson (2010)](https://doi.org/10.1002/jcc.21334) et l’article sur la version 1.2 d’[Eberhardt et coll. (2021)](https://doi.org/10.1021/acs.jcim.1c00203). |
| sPyRMSD | Comparaison des poses tenant compte de la symétrie. [MIT](https://github.com/RMeli/spyrmsd). | [Meli et Biggin (2020)](https://doi.org/10.1186/s13321-020-00455-2). |
| ESP-Sim | Évaluation de la similitude de forme et de la similitude électrostatique avec ESP-Sim. [MIT](https://github.com/hesther/espsim). | [Bolcato, Heid et Boström (2022)](https://doi.org/10.1021/acs.jcim.1c01535). |
| Dimorphite-DL | Énumération des états d’ionisation des ligands. [Apache-2.0](https://github.com/durrantlab/dimorphite_dl#license). | [Ropp et coll. (2019)](https://doi.org/10.1186/s13321-019-0336-9). |
| CREST et GFN2-xTB | CREST 3.0.2 utilise le modèle énergétique GFN2-xTB pour échantillonner les conformères. [CREST](https://github.com/crest-lab/crest#license) et [xTB](https://github.com/grimme-lab/xtb#license) indiquent la licence LGPL-3.0-or-later. | [Pracht et coll. (2024), CREST](https://doi.org/10.1063/5.0197592) et [Bannwarth, Ehlert et Grimme (2019), GFN2-xTB](https://doi.org/10.1021/acs.jctc.8b01176). |
| QupKake | Le criblage utilise trois points de contrôle publiés et xTB 6.4.1. Le [dépôt de QupKake](https://github.com/Shualdon/QupKake) indique la licence BSD-3-Clause pour le logiciel. Le [programme xTB](https://github.com/grimme-lab/xtb#license) a ses propres conditions sous licence LGPL. Aucune licence distincte n’a été relevée pour les points de contrôle. | [Abarbanel et Hutchison (2024)](https://doi.org/10.1021/acs.jctc.4c00328). |
| Jazzy | Descripteurs de l’hydratation moléculaire et des liaisons hydrogène. [Apache-2.0](https://github.com/AstraZeneca/jazzy). | [Ghiandoni et Caldeweyher (2023)](https://doi.org/10.1038/s41598-023-30089-x). |
| fastsolv | Le [logiciel](https://github.com/JacksonBurns/fastsolv) et les [quatre points de contrôle publiés pour la solubilité](https://zenodo.org/records/13943074) indiquent tous la licence MIT. | [Attia et coll. (2025)](https://doi.org/10.1038/s41467-025-62717-7) et [version publiée des points de contrôle](https://doi.org/10.5281/zenodo.13943074). |
| SCScore | Le criblage de la complexité de synthèse lit le modèle à empreintes booléennes publié dans le [dépôt sous licence MIT](https://github.com/connorcoley/scscore). Les réactions utilisées pour l’entraînement proviennent de Reaxys. | [Coley et coll. (2018)](https://doi.org/10.1021/acs.jcim.7b00622). |
| SyGMa | Le programme d’installation récupère deux tables de règles sur les métabolites dans la [distribution de SyGMa sous licence GPL-3.0](https://github.com/3D-e-Chem/sygma). | [Ridder et Wagener (2008)](https://doi.org/10.1002/cmdc.200700312). |
| CYPstrate | Le criblage des substrats des CYP utilise la version 0.0.25 du conteneur des auteurs. Le [dépôt du code source](https://github.com/molinfo-vienna/cypstrate) indique la licence BSD-3-Clause. Les dépendances incluses dans l’image conservent leurs propres conditions. | [Holmer et coll. (2021)](https://doi.org/10.3390/molecules26154678). |
| ToxScan | Un criblage lit les résultats exportés de la plateforme des auteurs. Un autre utilise un modèle d’Ames ajusté localement à partir des partitions de données de l’étude. Le [logiciel d’origine](https://github.com/FanmengWang/ToxScan) indique la licence GPL-3.0. Aucune autorisation distincte de redistribuer les prédictions exportées du service hébergé n’a été relevée. | [Wu et coll. (2025)](https://doi.org/10.1021/acs.est.5c04614). Précisez laquelle des deux méthodes a produit le résultat. |
| Badapple 2.0 | Le criblage lit les statistiques sur les squelettes moléculaires dans la base de données téléchargeable des auteurs. Le [dépôt de Badapple2](https://github.com/unmtransinfo/Badapple2) indique la licence BSD-3-Clause pour le code. Aucune licence distincte n’a été relevée pour la redistribution de la copie intégrale de la base de données. | [Ringer et coll. (2025)](https://doi.org/10.1021/acs.jcim.5c02297). |
| httk de l’EPA | Le paquet R de toxicocinétique à haut débit indique la licence [MIT](https://cran.r-project.org/web/packages/httk/index.html). Les données de référence précisent leurs propres sources. | [Pearce et coll. (2017)](https://doi.org/10.18637/jss.v079.i04). |
| PK-Sim | L’ancien criblage de l’exposition des organes utilisait le programme exécutable d’Open Systems Pharmacology. [GPL v2](https://github.com/Open-Systems-Pharmacology/PK-Sim#license). | [PK-Sim 12.3.173](https://github.com/Open-Systems-Pharmacology/PK-Sim/releases/tag/v12.3.173) et [Lippert et coll. (2019), Open Systems Pharmacology](https://doi.org/10.1002/psp4.12473). |
| Modèle de référence de la canagliflozine et libRoadRunner | Le projet d’origine indique les licences [CC BY-SA 4.0 pour les modèles SBML et la documentation, et MIT pour le code source](https://github.com/matthiaskoenig/canagliflozin-model#license). L’ancien témoin utilisait la version 0.8.0 du modèle avec le [solveur libRoadRunner sous licence Apache-2.0](https://github.com/sys-bio/roadrunner). | [Tereshchuk, Elias et König (2026), prépublication sur le modèle](https://doi.org/10.20944/preprints202601.2095.v1), [archive du modèle](https://doi.org/10.5281/zenodo.13759839) et [Somogyi et coll. (2015), libRoadRunner](https://doi.org/10.1093/bioinformatics/btv363). |
| CellProfiler | L’ancien criblage par mesures sur images utilisait CellProfiler 4.2.8. [BSD-3-Clause](https://github.com/CellProfiler/CellProfiler/blob/v4.2.8/LICENSE). | [Stirling et coll. (2021), CellProfiler 4](https://doi.org/10.1186/s12859-021-04344-9). |
| OpenFE | Le lecteur consulte les résultats enregistrés par le [logiciel OpenFE sous licence MIT](https://github.com/OpenFreeEnergy/openfe#license) pour l’énergie libre relative de liaison. | Citez la version d’OpenFE utilisée pour obtenir le résultat, par exemple [Alibay et coll. (2026), OpenFE 1.12.0](https://doi.org/10.5281/zenodo.21047548). |
| alchemlyb | Le criblage par intégration thermodynamique utilise [alchemlyb, sous licence BSD-3-Clause](https://github.com/alchemistry/alchemlyb). | [Wu et coll. (2024)](https://doi.org/10.21105/joss.06934). |
| pmx et PyMBAR | L’ancien lecteur utilisait PyMBAR pour vérifier les valeurs de travail enregistrées par pmx. Le projet [pmx](https://github.com/deGrootLab/pmx) indique la licence LGPL-3.0 et [PyMBAR](https://github.com/choderalab/pymbar), la licence MIT. | [Gapsys et coll. (2015), pmx](https://doi.org/10.1002/jcc.23804) et [Shirts et Chodera (2008), PyMBAR](https://doi.org/10.1063/1.2978177). |

### Données de référence

Le tableau ci-dessous présente les sources des mesures utilisées dans les criblages et
les bases de données consultées lors de la recherche de cibles. Dans chaque rapport,
citez les sources qui ont fourni des données pour l’exécution en question.

| Jeu de données | Licence | Utilisation |
| --- | --- | --- |
| Données exportées de l’[IEDB](https://www.iedb.org/) pour le panel DR de classe II | CC BY 4.0 | Entraînement du prédicteur de liaison de classe II ajusté dans ce dépôt. |
| [Matrices TEPITOPE](https://github.com/BenPorebski/tepitope) | The Unlicense | Évaluation des profils des poches de liaison des molécules DR de classe II. |
| [Données CYP d’OpenADMET et d’Octant](https://huggingface.co/datasets/openadmet/Octant_CYP_inhibition_reactivity_blog_release) | La [fiche du jeu de données](https://huggingface.co/datasets/openadmet/Octant_CYP_inhibition_reactivity_blog_release/raw/main/README.md) indique CC BY 4.0 dans les métadonnées et Apache 2.0 au bas de la page. La licence applicable aux données reste à déterminer. | Mesures relatives aux CYP. Les auteurs demandent de fournir un lien vers le jeu de données et de citer [*Building the OpenADMET Data Engine*](https://openadmet.org/Octant_CYP_blog_post/). |
| OASis v1 ([Zenodo 5164685](https://doi.org/10.5281/zenodo.5164685)) | CC BY 4.0 | Ensemble de peptides humains de neuf résidus accessible par le sous-ensemble fourni avec `promb`. |
| Protéome humain d’UniProt `UP000005640_9606` | CC BY 4.0 | Référence pour la recherche de liaisons hors cible. Citez la version et [l’article sur UniProt](https://doi.org/10.1093/nar/gkae1010). |
| Séquences UniProt `P02768`, `P01857`, `P0CG47` | CC BY 4.0 | L’albumine sérique, la région constante de l’IgG1 et l’ubiquitine B servent de protéines tolérées de référence. Les axes du CMH de classe I et de classe II comparent la densité peptidique du candidat à celle de ces protéines. |
| Bases de données de Commec sur les risques biologiques et les séquences bénignes | MIT | Criblage de biosûreté. |
| [BindingDB](https://bindingdb.org/rwd/bind/info.jsp) | CC BY 4.0 pour les données organisées par l’équipe de BindingDB et CC BY-SA 3.0 pour celles importées de ChEMBL. | Conservez la source de chaque mesure et citez [Liu et coll.](https://doi.org/10.1093/nar/gkae1075) pour la base de données. |
| Mesures de panels issues de ChEMBL | CC BY-SA 3.0 | Activités mesurées pour les panels de ligands. |
| Human Protein Atlas | Les [conditions actuelles du HPA](https://www.proteinatlas.org/about/licence) indiquent CC BY 4.0 pour le contenu de la base de données protégé par le droit d’auteur, sous réserve d’exceptions pour les contenus de tiers. La [version 22](https://v22.proteinatlas.org/about/licence) utilisait CC BY-SA 3.0. | Pour le tableau de l’expression différentielle dans le sang selon la maladie, citez [Álvez et coll., 2025](https://doi.org/10.1126/science.adx2678). Consignez la version, l’adresse URL du tableau et la date de consultation pour déterminer les conditions applicables. |
| IUPHAR/BPS Guide to Pharmacology | [ODbL 1.0 pour la base de données et CC BY-SA 4.0 pour son contenu](https://www.guidetopharmacology.org/webServices.jsp) | Recherches pharmacologiques. Citez [l’article sur la base de données](https://doi.org/10.1093/nar/gkaf1067) et conservez la fiche d’origine. |
| DepMap 24Q4 et GTEx v8 | [DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1) est sous licence CC BY 4.0. Pour les données publiques d’expression de GTEx, consultez les [consignes de GTEx sur les remerciements et la date de consultation](https://gtexportal.org/home/license). | Pour les exécutions de CellGemma qui utilisent ces témoins de référence, indiquez la source utilisée. Citez la version de DepMap ou [l’étude GTEx v8](https://doi.org/10.1126/science.aaz1776), selon le cas. |
| Ginkgo GDPa1 | Ginkgo indique la licence CC BY 4.0 et précise une condition relative à la vente, au transfert ou à l’octroi de licences à des fins commerciales pour le jeu de données ou son contenu. [Libellé de l’éditeur](https://huggingface.co/datasets/ginkgo-datapoints/GDPa1/blob/main/LICENSE.md) | Données d’entraînement de CrossAbSense. Citez la [version de GDPa1](https://huggingface.co/datasets/ginkgo-datapoints/GDPa1). |
| OpenAntigens (consultation autonome retirée) | Apache-2.0 pour le logiciel, CC BY 4.0 pour les annotations générées et conditions d’origine pour les champs importés. [Conditions d’OpenAntigens](https://openantigens.org/terms.html) | Citez la version consultée et [Teixeira et coll.](https://doi.org/10.1093/nar/gkag1051). |
| CATH S95 v4.4 | [CC BY 4.0](https://www.cathdb.info/support/faq) | Consignez la version pour chaque attribution de domaine et citez [l’article sur CATH v4.4](https://doi.org/10.1093/nar/gkae1087). Pour une attribution par Foldseek, citez aussi la [méthode Foldseek](https://doi.org/10.1038/s41587-023-01773-0). |
| Open Targets Platform | [CC0 pour les données de la plateforme](https://platform-docs.opentargets.org/licence) | Associations entre cibles et maladies. Citez la version consultée et [l’article sur la plateforme](https://doi.org/10.1093/nar/gkag1232). |
| AqSolDB et BigSolDB | [Version d’AqSolDB](https://doi.org/10.7910/DVN/OVHAW8) sous CC0. [Version de BigSolDB](https://zenodo.org/records/6984601) sous CC BY 4.0. | Indiquez la collection utilisée pour les mesures de solubilité ou l’entraînement du modèle. AqSolDB demande de citer le jeu de données et [l’étude](https://doi.org/10.1038/s41597-019-0151-1). |
| Réseau d’interactions physiques de STRING (consultation autonome retirée) | [CC BY 4.0 pour les données de STRING](https://en.string-db.org/cgi/access?footer_active_subpage=licensing) | Pour chaque interaction présentée, consignez le type de réseau et sa version. Citez [Szklarczyk et coll., 2025](https://academic.oup.com/nar/article/53/D1/D730/7903368). |
| UniRef50 | [CC BY 4.0 pour les données d’UniProt](https://www.uniprot.org/help/license) | Pour indiquer l’appartenance à un groupe, consignez la version et l’identifiant du groupe. Citez [Suzek et coll., 2015](https://doi.org/10.1093/bioinformatics/btu739). |
| Ensembl Compara | Ensembl permet l’utilisation sans restriction des données qu’il produit. Les fiches importées peuvent être soumises à des conditions supplémentaires. [Conditions d’Ensembl](https://www.ensembl.org/info/about/legal/disclaimer.html) | Pour chaque paralogue signalé, citez la version d’Ensembl et [Herrero et coll., 2016](https://doi.org/10.1093/database/bav096). |
| Dictionnaire des composants chimiques de la wwPDB | [CC0 1.0 pour les données des archives PDB](https://www.wwpdb.org/about/usage-policies) | Référence pour la géométrie des liaisons. Consignez l’identifiant du composant et la version du dictionnaire. Citez [Westbrook et coll., 2015](https://doi.org/10.1093/bioinformatics/btu789). |
| PeptideAtlas | [CC BY-NC 4.0 pour les produits de données de PeptideAtlas](https://peptideatlas.org/funding.php) | La recherche récupère une annotation de source pour la protéine au moyen de l’API Proteins de l’EBI. Si vous utilisez directement une version de l’Atlas, citez cette version et la publication que [PeptideAtlas](https://peptideatlas.org/) lui associe. |
| NCBI Gene | Les documents produits par le gouvernement américain appartiennent au domaine public aux États-Unis. Les contributions de tiers peuvent faire l’objet de droits distincts. [Politique du NCBI](https://www.ncbi.nlm.nih.gov/home/about/policies/) | La recherche récupère l’identifiant Gene et le résumé. Citez la fiche du gène et [Brown et coll., 2015](https://doi.org/10.1093/nar/gku1055). |
| IntAct | [CC BY 4.0 pour les données d’interaction d’IMEx](https://www.imexconsortium.org/about/) | La recherche renvoie un nombre d’interactions. Précisez la requête et la date de consultation. Citez [del Toro et coll., 2022](https://doi.org/10.1093/nar/gkab1006). |
| PRIDE | Les conditions varient selon le dépôt. PRIDE indique CC0 pour les dépôts récents et les conditions de l’EMBL-EBI pour les dépôts plus anciens. [Guide des licences de PRIDE](https://github.com/orgs/PRIDE-Archive/discussions/16) | La recherche renvoie les titres des projets. Pour chaque étude utilisée, indiquez le numéro d’accès et la publication, puis citez [Perez-Riverol et coll., 2025](https://doi.org/10.1093/nar/gkae1011). |
| Therapeutic Target Database (TTD) | Les auteurs offrent un accès public. La [page de téléchargement](https://ttd.idrblab.cn/full-data-download) n’accorde aucune licence générale de redistribution des fichiers de la base de données. | La recherche renvoie le nom de la cible correspondante et le symbole du gène. Citez la version et [Zhang et coll., TTD 2026](https://doi.org/10.1093/nar/gkaf1154). |

Sur la page d’exportation de l’IEDB, la mention CC BY 4.0 figure dans le champ
`dcterms:license` des métadonnées JSON-LD. Cette source a été consultée le
17 novembre 2026. L’extrait est conservé sur disque avec le tableau téléchargé.
Dans BindingDB et ChEMBL, chaque ligne précise sa licence. Les fiches produites à
partir de ces bases indiquent donc la référence propre à chaque ligne.

### Outils facultatifs

| Outil | Licence | Utilisation dans le projet |
| --- | --- | --- |
| [Foldseek](https://github.com/steineggerlab/foldseek) | GPL-3.0 | Le criblage de la nouveauté structurale utilise Foldseek. Il vous revient de télécharger le programme exécutable et les bases de données, dont la taille va de 1,5 Go pour Swiss-Prot à 114 Go pour AlphaFold/UniProt50. |
| [BioPhi](https://github.com/Merck/BioPhi) | MIT | BioPhi exige conda et une base de données de 21,5 Go. Le projet utilise `promb` pour accéder au score OASis. |
| [BayeshERG](https://github.com/GIST-CSBL/BayeshERG#license) | MIT pour le code. Pour les poids et certains résultats, les auteurs mentionnent CC BY-NC 4.0 et renvoient à un [fichier CC BY-NC-SA 4.0](https://github.com/GIST-CSBL/BayeshERG/blob/main/CC-BY-NC-SA-4.0). Les deux licences restreignent l’utilisation commerciale. Il reste à déterminer si l’obligation de partage dans les mêmes conditions s’applique aussi. | Prédiction facultative du blocage du canal hERG. Citez [Kim et coll., 2022](https://doi.org/10.1093/bib/bbac211). |

### Références à citer pour chaque criblage

Citez les outils dont vous présentez les résultats. Si vous consultez des données
de référence ou utilisez les résultats d’un ajustement effectué ailleurs, indiquez
aussi la version du jeu de données ou du logiciel qui a produit les résultats.

- **DeepSP** — Kalejaye LA, Wu I-E, Terry T, Lai P-K. *DeepSP: Deep learning-based spatial properties to predict monoclonal antibody stability.* Comput Struct Biotechnol J 23:2220–2229 (2024). [10.1016/j.csbj.2024.05.029](https://doi.org/10.1016/j.csbj.2024.05.029)
- **DeepViscosity** — Kalejaye LA, Chu J-M, Wu I-E, et coll., Lai P-K. *Accelerating high-concentration monoclonal antibody development with large-scale viscosity data and ensemble deep learning.* mAbs 17(1):2483944 (2025). [10.1080/19420862.2025.2483944](https://doi.org/10.1080/19420862.2025.2483944)
- **ANARCII** — Greenshields-Watson A, Agarwal P, Robinson SA, et coll. *ANARCII enables alignment-free antigen receptor numbering using a generalised language model.* Communications Biology 9, 1085 (2026). [Article](https://doi.org/10.1038/s42003-026-10186-z)
- **RDKit** — *RDKit: Open-source cheminformatics*, version 2025.09.6. [Référence de cette version du logiciel](https://doi.org/10.5281/zenodo.18797641)
- **CellGemma E4B** — Wang E, Mahmoudieh P, Zhou W, et coll. *Predicting Transcriptional Responses to Diverse Perturbations with CellGemma.* Rapport technique, 1er décembre 2026. [Rapport](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf)
- **AbLang-2** — Olsen TH, Moal IH, Deane CM. *Addressing the antibody germline bias and its effect on language models for improved antibody design.* Bioinformatics 40(11) (2024). [10.1093/bioinformatics/btae618](https://doi.org/10.1093/bioinformatics/btae618)
- **BioPhi et OASis** — Prihoda D, Maamary J, Waight A, et coll., Bitton DA. *BioPhi: A platform for antibody design, humanization, and humanness evaluation based on natural antibody repertoires and deep learning.* mAbs 14(1):2020203 (2022). [10.1080/19420862.2021.2020203](https://doi.org/10.1080/19420862.2021.2020203)
- **MHCflurry 2.0** — O'Donnell TJ, Rubinsteyn A, Laserson U. *MHCflurry 2.0: Improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing.* Cell Syst 11(1):42–48.e7 (2020). [10.1016/j.cels.2020.06.010](https://doi.org/10.1016/j.cels.2020.06.010)
- **IEDB** — Vita R, Blazeska N, Marrama D, et coll. *The Immune Epitope Database (IEDB): 2024 update.* Nucleic Acids Research 53, D436–D443 (2025). [Article](https://doi.org/10.1093/nar/gkae1092) · [Consignes de citation de l’IEDB](https://discuss.iedb.org/t/citing-the-iedb/63)
- **TEPITOPE** — Sturniolo T, Bono E, Ding J, et coll., Hammer J. *Generation of tissue-specific and promiscuous HLA ligand databases using DNA microarrays and virtual HLA class II matrices.* Nat Biotechnol 17(6):555–561 (1999). [10.1038/9858](https://doi.org/10.1038/9858)
- **DockQ v2** — Mirabello C, Wallner B. *DockQ v2: improved automatic quality measure for protein multimers, nucleic acids, and small molecules.* Bioinformatics 40(10) (2024). [10.1093/bioinformatics/btae586](https://doi.org/10.1093/bioinformatics/btae586)
- **ProLIF** — Bouysset C, Fiorucci S. *ProLIF: a library to encode molecular interactions as fingerprints.* J Cheminform 13(1):72 (2021). [10.1186/s13321-021-00548-6](https://doi.org/10.1186/s13321-021-00548-6)
- **PoseBusters** — Buttenschoen M, Morris GM, Deane CM. *PoseBusters: AI-based docking methods fail to generate physically valid poses or generalise to novel sequences.* Chem Sci 15(9):3130–3139 (2024). [10.1039/d3sc04185a](https://doi.org/10.1039/d3sc04185a)
- **ADMET-AI** — Swanson K, Walther P, Leitz J, et coll., Zou J. *ADMET-AI: a machine learning ADMET platform for evaluation of large-scale chemical libraries.* Bioinformatics 40(7) (2024). [10.1093/bioinformatics/btae416](https://doi.org/10.1093/bioinformatics/btae416)
- **Chemprop** — Heid E, Greenman KP, Chung Y, et coll., McGill CJ. *Chemprop: A machine learning package for chemical property prediction.* J Chem Inf Model 64(1):9–17 (2024). [10.1021/acs.jcim.3c01250](https://doi.org/10.1021/acs.jcim.3c01250)
- **ThermoMPNN** — Dieckhaus H, Brocidiacono M, Randolph NZ, Kuhlman B. *Transfer learning to leverage larger datasets for improved prediction of protein stability changes.* Proc Natl Acad Sci USA 121(6):e2314853121 (2024). [10.1073/pnas.2314853121](https://doi.org/10.1073/pnas.2314853121)
- **MMseqs2** — Steinegger M, Söding J. *MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets.* Nat Biotechnol 35(11):1026–1028 (2017). [10.1038/nbt.3988](https://doi.org/10.1038/nbt.3988)
- **Foldseek** — van Kempen M, Kim SS, Tumescheit C, et coll., Steinegger M. *Fast and accurate protein structure search with Foldseek.* Nat Biotechnol 42(2):243–246 (2024). [10.1038/s41587-023-01773-0](https://doi.org/10.1038/s41587-023-01773-0)
- **BayeshERG** — Kim H, Park M, Lee I, Nam H. *BayeshERG: a robust, reliable and interpretable deep learning model for predicting hERG channel blockers.* Brief Bioinform 23(4) (2022). [10.1093/bib/bbac211](https://doi.org/10.1093/bib/bbac211)

- **ConfRover / RBase** — Shen Y, Wang L, Yuan H, Wang Y, Yang B, Gu Q. *Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression.* NeurIPS 2025. [Communication présentée au congrès](https://doi.org/10.52202/085713-3666)

```bibtex
@inproceedings{confrover2025,
  title={Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression},
  author={Shen, Yuning and Wang, Lihao and Yuan, Huizhuo and Wang, Yan and Yang, Bangji and Gu, Quanquan},
  booktitle={Advances in Neural Information Processing Systems},
  doi={10.52202/085713-3666},
  year={2025}
}
```

Les seuils publiés sont présentés selon la définition de leurs auteurs et accompagnés
de leurs propres références.

- Le seuil de 0,5 du TM-score pour reconnaître un même repliement (Xu et Zhang, *Bioinformatics* 26(7), p. 889–895, 2010).
- La règle sur l’étendue de la réponse en anticorps antimédicaments (ADA) pour le panel DR (Paul et coll., *J Immunol Methods* 422, p. 28–34, 2015, [10.1016/j.jim.2015.03.022](https://doi.org/10.1016/j.jim.2015.03.022)).
- Le score d’immunogénicité des peptides de neuf résidus de classe I (Calis et coll., *PLoS Comput Biol*, 2013, [10.1371/journal.pcbi.1003266](https://doi.org/10.1371/journal.pcbi.1003266)).
- La complémentarité de forme (Lawrence et Colman, 1993).
- L’indice d’instabilité (Guruprasad et coll., 1990).
- La règle des cinq de Lipinski (1997).

Les seuils proposés par le programme portent la mention `suggested` dans le code et
les fichiers de configuration. Ils ne sont jamais présentés comme des valeurs publiées.

## Comment citer le projet

Le code de RFD4-Proteina et les poids de son modèle natif sont sous licence
BSD-3-Clause. Les données d’entraînement et les composants facultatifs de
repliement ont leurs propres conditions d’utilisation. Lorsque vous présentez des
résultats, précisez les révisions du code et du point de contrôle en plus de
citer l’article.

[Licence du dépôt](LICENSE) · [Version du modèle et référence du logiciel](https://huggingface.co/nvidia/RFD4-Proteina#license)

Si vous utilisez RFD4-Proteina dans vos travaux de recherche, veuillez citer l’article
[*Biomolecular design through latent reasoning with RFD4-Proteina*](https://www.biorxiv.org/content/10.64898/2026.11.12.766037v1).

```bibtex
@article{corley2026rfd4proteina,
  title        = {Biomolecular design through latent reasoning with {RFD4-Proteina}},
  author       = {Corley, Nathaniel and Didi, Kieran and Kazman, Maxwell W. and Brent, Rafael I. and others},
  year         = {2026},
  journal      = {bioRxiv},
  doi          = {10.64898/2026.11.12.766037},
  url          = {https://www.biorxiv.org/content/10.64898/2026.11.12.766037v1}
}
```

Consultez la [page du projet](https://rfd4-proteina.org/#citations) pour obtenir les références à jour.

[Documentation](https://rfd4-proteina.org/latest/) · [Contribuer au projet](https://rfd4-proteina.org/latest/contributing/index.html) · [Licence BSD à trois clauses](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/LICENSE)

# Code de conduite du Contributor Covenant 3.0

## Notre engagement

Nous nous engageons à faire de notre communauté un milieu accueillant, sécuritaire
et équitable pour tout le monde.

Nous voulons créer un milieu qui respecte et valorise la dignité, les droits et
les contributions de chaque personne, quels que soient notamment sa race, son
origine ethnique, sa caste, sa couleur, son âge, ses caractéristiques physiques,
sa neurodiversité, sa situation de handicap, son sexe ou son genre, son identité
ou son expression de genre, son orientation sexuelle, sa langue, sa philosophie ou
sa religion, son origine nationale ou sociale, sa situation socioéconomique, son
niveau de scolarité ou toute autre caractéristique.

Toute personne qui participe de bonne foi et qui respecte le présent engagement
bénéficie des mêmes droits de participation.

## Comportements encouragés

Les normes sociales varient d’un milieu à l’autre. Nous nous efforçons de répondre
aux attentes de la communauté en matière de conduite. Nous reconnaissons aussi que
la culture, le parcours ou la langue maternelle d’une personne peuvent l’amener à
interpréter nos paroles et nos gestes autrement que nous le souhaitions.

Nous nous engageons à faire preuve de considération les uns envers les autres et
à mettre nos valeurs communes en pratique.

1. Respecter la **mission de notre communauté**, ses activités et ses façons de se réunir.
2. Faire preuve de **bienveillance et d’honnêteté** dans nos échanges.
3. Respecter **la diversité des points de vue et des expériences**.
4. **Assumer la responsabilité** de nos gestes et de nos contributions.
5. Formuler des **commentaires constructifs** avec tact et les accueillir avec ouverture.
6. Nous engager à **réparer les torts** que nous causons.
7. Agir de toute autre manière qui favorise et préserve le **bien-être de notre communauté**.

## Comportements interdits

Nous convenons de proscrire les comportements suivants au sein de notre communauté.
Adopter l’un de ces comportements, menacer de le faire ou en faire la promotion
constitue un manquement au code de conduite.

1. **Harcèlement** — Ne pas respecter des limites clairement exprimées ou continuer à solliciter inutilement une personne après qu’elle a clairement demandé qu’on cesse de le faire.
2. **Attaques personnelles** — Tenir des propos insultants, dévalorisants ou méprisants à l’endroit d’un membre de la communauté ou d’un groupe de personnes.
3. **Stéréotypes ou discrimination** — Attribuer à une personne des traits de personnalité ou des comportements en fonction d’aspects immuables de son identité ou de ses caractéristiques.
4. **Sexualisation** — Adopter un comportement dont le degré d’intimité serait généralement jugé inapproprié compte tenu du contexte ou de la mission de la communauté.
5. **Atteinte à la confidentialité** — Communiquer ou utiliser des renseignements personnels ou privés sur une personne sans sa permission.
6. **Mise en danger** — Commettre des actes de violence ou causer d’autres torts à une personne ou à un groupe, encourager de tels gestes ou menacer de les poser.
7. Adopter tout autre comportement qui **menace le bien-être de notre communauté**.

### Autres restrictions

1. **Fausse identité** — Se faire passer pour une autre personne, quel qu’en soit le motif, y compris pour se soustraire à une mesure disciplinaire.
2. **Omission des sources** — Omettre d’attribuer correctement les contenus que l’on partage à leurs sources.
3. **Contenu promotionnel** — Diffuser de la publicité ou du contenu commercial d’une manière qui contrevient aux normes de la communauté.
4. **Communication irresponsable** — Manquer de discernement dans la présentation de contenus qui montrent ou décrivent d’autres comportements interdits ou qui renvoient à de tels comportements.

## Signaler un incident

Des tensions peuvent survenir même quand les membres de la communauté font de leur
mieux pour collaborer. Un désaccord ne constitue pas forcément un manquement au code.
Les comportements et les normes que le code encourage aident à prévenir les conflits
et à limiter les torts.

Il est important de signaler rapidement tout incident. Si vous croyez qu’il y a eu
un manquement, écrivez à l’équipe de modération par courriel à
[Artificial.intelligence.canada@gmail.com](mailto:Artificial.intelligence.canada@gmail.com).

L’équipe de modération prend chaque signalement au sérieux et fait tout son possible
pour y répondre rapidement. Elle enquête sur tous les signalements. Elle peut
examiner les messages, les journaux d’activité et les enregistrements ou interroger
les témoins et les autres personnes concernées.

L’équipe veille à ce que l’enquête et les mesures prises soient aussi transparentes
que possible, tout en accordant la priorité à la sécurité et à la confidentialité.
Elle intervient donc en privé auprès des personnes concernées. Si celles-ci en
conviennent, la solution retenue peut prévoir une communication à l’ensemble de la
communauté.

## Intervenir et réparer les torts

Si l’enquête de l’équipe de modération établit qu’il y a eu un manquement au code
de conduite, l’équipe peut s’appuyer sur les quatre niveaux d’intervention suivants
pour déterminer la meilleure façon de réparer les torts. Elle tient compte des
répercussions de l’incident sur les personnes concernées et sur l’ensemble de la
communauté. Selon la gravité du manquement, elle peut passer directement à un
niveau supérieur.

### 1. Avertissement

- **Situation** — Un incident ou une série d’incidents constitue un manquement.
- **Mesure** — L’équipe de modération transmet un avertissement écrit en privé.
- **Réparation** — La personne peut présenter des excuses par écrit en privé, reconnaître sa responsabilité et demander des précisions sur les attentes de la communauté.

### 2. Restriction temporaire des activités

- **Situation** — Un manquement ayant déjà fait l’objet d’un avertissement se répète, ou un manquement plus grave survient pour la première fois.
- **Mesure** — L’équipe de modération transmet en privé un avertissement écrit assorti d’une période de retrait d’une durée déterminée. Ce temps d’arrêt souligne la gravité de la situation et donne aux personnes concernées le temps de prendre du recul. Il peut se limiter à certains canaux de communication ou aux échanges avec certaines personnes.
- **Réparation** — La personne peut présenter des excuses, profiter du temps d’arrêt pour réfléchir à ses gestes et à leurs répercussions, puis préparer avec soin son retour dans les espaces communautaires.

### 3. Suspension temporaire

- **Situation** — Les manquements se répètent malgré les avertissements de l’équipe de modération, ou un seul manquement grave survient.
- **Mesure** — L’équipe transmet en privé un avertissement écrit qui précise les conditions du retour. En général, la suspension donne à la personne le temps de réfléchir à son comportement et aux correctifs possibles.
- **Réparation** — La personne respecte l’esprit de la suspension, satisfait aux conditions de retour et réfléchit à la façon de réintégrer la communauté une fois la suspension levée.

### 4. Exclusion définitive

- **Situation** — Les manquements persistent malgré les autres mesures, ou un manquement est si grave que l’équipe de modération estime impossible d’assurer la sécurité de la communauté si la personne en demeure membre.
- **Mesure** — La personne perd l’accès à tous les espaces, outils et canaux de communication de la communauté. L’exclusion définitive doit rester exceptionnelle et reposer sur des motifs solides. En règle générale, on n’y recourt que si les autres mesures n’ont pas permis de modifier le comportement.
- **Réparation** — Dans les cas de cette gravité, aucune réparation n’est possible.

Ces niveaux d’intervention servent de guide. Les responsables de la communauté
conservent leur pouvoir d’appréciation et exercent leur jugement dans l’intérêt
de la communauté.

## Champ d’application

Ce code de conduite s’applique dans tous les espaces de la communauté et chaque fois
qu’une personne représente officiellement la communauté, en public ou ailleurs.
C’est notamment le cas lorsqu’une personne utilise une adresse de courriel officielle,
publie un message sur un compte officiel dans les médias sociaux ou agit à titre
de représentante désignée de la communauté lors d’un événement en ligne ou en personne.

## Attribution

Ce code de conduite est adapté de la [version 3.0 du Contributor Covenant](https://www.contributor-covenant.org/version/3/0/).
La présente version est une traduction en français québécois du texte adapté pour ce projet.

L’Organization for Ethical Source est responsable du Contributor Covenant, qui est
diffusé sous [licence CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

Consultez la [foire aux questions](https://www.contributor-covenant.org/faq) du Contributor Covenant, ses [traductions](https://www.contributor-covenant.org/translations)
et ses [ressources sur l’application du code et les règles de vie communautaire](https://www.contributor-covenant.org/resources).
Les niveaux d’intervention s’inspirent des travaux de [l’équipe de Mozilla responsable du code de conduite](https://github.com/mozilla/inclusion).
