# Simulateur stochastique de réactions chimiques

[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

Implémentation modulaire en Python de l'**algorithme stochastique exact de Gillespie, méthode directe (SSA)**, destinée à simuler des réseaux de réactions chimiques stochastiques en milieu homogène et bien mélangé.

Le projet propose des objets réutilisables pour représenter les réactions et les réseaux, un simulateur événementiel, une génération aléatoire reproductible, le calcul de moyennes sur plusieurs simulations, des fonctions de visualisation et une suite de tests.

> **Périmètre scientifique :** le code constitue une base générique pour des réseaux de réactions à populations discrètes. Les constantes cinétiques doivent être définies conformément à la convention de propension décrite ci-dessous. Dans l'exemple de Lotka, une population est actuellement considérée comme un réservoir fixe : il ne s'agit donc pas d'un modèle de Lotka entièrement dynamique à trois espèces.

## Sommaire

- [Fonctionnalités](#fonctionnalités)
- [Principe de l'algorithme de Gillespie](#principe-de-lalgorithme-de-gillespie)
- [Convention de propension](#convention-de-propension)
- [Structure du projet](#structure-du-projet)
- [Installation](#installation)
- [Démarrage rapide](#démarrage-rapide)
- [Exécution des exemples](#exécution-des-exemples)
- [Lancer les tests](#lancer-les-tests)
- [Architecture du code](#architecture-du-code)
- [Résultats d'une simulation](#résultats-dune-simulation)
- [Hypothèses et limites scientifiques](#hypothèses-et-limites-scientifiques)
- [Auteur](#auteur)

## Fonctionnalités

- Définition des réactions à partir des coefficients stœchiométriques des réactifs et des produits.
- Construction de réseaux comportant un nombre quelconque d'espèces et de réactions.
- Calcul des propensions selon la loi d'action de masse combinatoire.
- Simulation des événements avec la méthode directe exacte de Gillespie.
- Reproductibilité des trajectoires grâce à une graine aléatoire.
- Contrôle de la fréquence d'enregistrement des états.
- Estimation des trajectoires moyennes à partir de simulations indépendantes.
- Tracé des trajectoires individuelles et des moyennes d'ensemble.
- Tests automatisés avec pytest.

## Principe de l'algorithme de Gillespie

L'algorithme stochastique de simulation de Gillespie décrit l'évolution temporelle d'un système homogène dans lequel les réactions chimiques se produisent de manière aléatoire.

L'état du système est représenté par le vecteur

\[
\mathbf{n}(t) = (n_1(t), n_2(t), \ldots, n_S(t)),
\]

où chaque composante correspond au nombre entier de molécules d'une espèce chimique. Chaque réaction \(\mu\) possède une propension \(a_\mu(\mathbf{n})\), qui représente son taux instantané de réalisation dans l'état courant.

La propension totale est :

\[
a_0(\mathbf{n}) = \sum_{\mu=1}^{M} a_\mu(\mathbf{n}).
\]

À chaque itération, la méthode directe effectue deux tirages aléatoires :

1. **Temps d'attente :** tirage du délai avant le prochain événement selon une loi exponentielle :

   \[
   \tau = -\frac{\ln(U_1)}{a_0},
   \]

   où \(U_1\) suit une loi uniforme entre 0 et 1.

2. **Sélection de la réaction :** choix de la réaction \(\mu\) avec la probabilité :

   \[
   P(\mu \mid \mathbf{n}) = \frac{a_\mu(\mathbf{n})}{a_0(\mathbf{n})}.
   \]

La réaction sélectionnée modifie les populations selon ses coefficients stœchiométriques. Le processus recommence jusqu'à atteindre le temps final demandé, jusqu'à ce qu'aucune réaction ne soit possible ou jusqu'à atteindre le nombre maximal d'événements.

Si la propension totale est nulle, aucune réaction ne peut se produire : la simulation s'arrête avec la raison `no_enabled_reactions`.

## Convention de propension

Pour une réaction \(\mu\), on note \(\nu_{i\mu}\) le nombre de molécules de l'espèce \(i\) nécessaires parmi les réactifs. Cette implémentation utilise la propension combinatoire :

\[
a_\mu(\mathbf{n}) =
c_\mu \prod_i \binom{n_i}{\nu_{i\mu}},
\]

où \(c_\mu\) est le paramètre de taux transmis à l'objet `Reaction`.

Exemples :

| Réaction | Propension utilisée dans le projet |
|---|---|
| \(A \rightarrow B\) | \(c A\) |
| \(A+B \rightarrow C\) | \(c A B\) |
| \(2A \rightarrow B\) | \(c \binom{A}{2} = c A(A-1)/2\) |
| \(A+2B \rightarrow C\) | \(c A\binom{B}{2}\) |

Cette convention est importante : certaines références définissent les constantes macroscopiques avec des facteurs supplémentaires liés aux factorielles ou au volume. Avant de comparer une simulation à un article, à un modèle d'équations différentielles ou à un autre logiciel, il faut vérifier que la définition de la constante stochastique est identique.

## Structure du projet

```text
stochastic-chemical-reaction-simulator/
├── examples/
│   ├── basic_reactions.py
│   └── lotka.py
├── src/
│   └── stochchem/
│       ├── __init__.py
│       ├── reaction.py
│       ├── network.py
│       ├── simulator.py
│       ├── ensemble.py
│       └── plotting.py
├── tests/
│   └── test_simulator.py
├── .gitignore
├── pyproject.toml
├── README.md
└── README.fr.md
```

## Installation

Python **3.10 ou une version ultérieure** est nécessaire.

Créer un environnement virtuel :

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
```

Sous macOS ou Linux :

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Installer le projet et sa dépendance de développement :

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

Dépendances à l'exécution :

- **NumPy** : tableaux numériques, sommes cumulées des propensions et génération de nombres aléatoires.
- **Matplotlib** : visualisation des trajectoires et des moyennes.

Dépendance de développement optionnelle :

- **pytest** : exécution des tests.

## Démarrage rapide

L'exemple suivant simule la réaction \(A+B\rightarrow C\) :

```python
from stochchem import Reaction, ReactionNetwork, simulate
from stochchem.plotting import plot_trajectory

# Définition d'une réaction.
reaction = Reaction(
    reactants={"A": 1, "B": 1},
    products={"C": 1},
    rate=1.0,
    name="A + B -> C",
)

# Construction du réseau réactionnel.
network = ReactionNetwork([reaction])

# Exécution d'une trajectoire stochastique.
result = simulate(
    network,
    initial_state={"A": 30, "B": 30, "C": 0},
    t_max=2.0,
    seed=42,
    record_every=1,
)

print("Nombre d'événements :", result.events)
print("Raison de l'arrêt :", result.stopped_by)
print("Population finale de A :", result["A"][-1])

plot_trajectory(result, title="A + B -> C")
```

La graine aléatoire permet de reproduire la trajectoire dans un même environnement logiciel et avec la même implémentation.

## Exécution des exemples

Depuis la racine du dépôt, après installation :

```bash
python examples/basic_reactions.py
python examples/lotka.py
```

Les scripts enregistrent les figures dans le répertoire courant :

- `A_B_to_C.png` : une trajectoire pour \(A+B\rightarrow C\).
- `lotka.png` : une trajectoire pour l'exemple réduit de type Lotka.

### Exemple de Lotka : précision sur le modèle

L'exemple suit trois espèces, `Y1`, `Y2` et `Z`, avec les réactions :

- \(Y1\rightarrow 2Y1\), de paramètre de taux 10 ;
- \(Y1+Y2\rightarrow 2Y2\), de paramètre de taux 0,01 ;
- \(Y2\rightarrow Z\), de paramètre de taux 10.

La première réaction représente \(X+Y1\rightarrow 2Y1\) en considérant \(X\) comme un réservoir de population constante et en intégrant son abondance fixe dans le premier paramètre de taux. Par conséquent, \(X\) n'est pas simulée et sa population ne varie pas. Pour simuler un système de Lotka entièrement dynamique, il faut ajouter \(X\) comme espèce explicite et définir toutes les réactions avec leur stœchiométrie et leurs constantes de propension appropriées.

## Lancer les tests

Depuis la racine du dépôt :

```bash
python -m pytest -v
```

Les tests actuels vérifient :

- la réalisation de la réaction \(A+B\rightarrow C\) dans une simulation suffisamment longue ;
- une réaction unimoléculaire \(A\rightarrow B\) ;
- la nécessité de disposer de deux molécules pour la dimérisation \(2A\rightarrow B\), ainsi que sa propension combinatoire.

Ces tests constituent des vérifications de non-régression utiles, mais ne représentent pas une validation complète de tous les réseaux réactionnels ou de tous les cas limites numériques.

## Architecture du code

Le package se trouve dans `src/stochchem/`. Chaque module possède une responsabilité principale.

### 1. `reaction.py` — définir une réaction

La classe de données `Reaction` stocke :

- `reactants` : les espèces et leurs coefficients stœchiométriques parmi les réactifs ;
- `products` : les espèces et leurs coefficients parmi les produits ;
- `rate` : le paramètre de taux non négatif \(c_\mu\) ;
- `name` : un nom descriptif de la réaction.

Sa méthode `propensity(state)` calcule la propension combinatoire. Si l'état ne contient pas assez de molécules réactives, la propension vaut zéro. Sa méthode `net_change()` calcule la variation de population de chaque espèce après la réaction.

Par exemple, pour \(2A\rightarrow B\), les variations sont \(\Delta A=-2\) et \(\Delta B=+1\).

### 2. `network.py` — construire le réseau réactionnel

La classe `ReactionNetwork` regroupe les réactions dans un même modèle.

- `species` renvoie la liste triée des espèces présentes dans le réseau.
- `validate_state(...)` vérifie les populations initiales et attribue zéro aux espèces du réseau qui ne sont pas indiquées.
- `propensities(...)` calcule la propension de chaque réaction et renvoie un tableau NumPy.
- `apply(...)` applique la réaction sélectionnée après avoir vérifié que les quantités de réactifs sont suffisantes.

Cette organisation sépare le modèle chimique de l'algorithme de simulation.

### 3. `simulator.py` — simuler une trajectoire de Gillespie

La fonction `simulate(...)` implémente la boucle de la méthode directe :

1. Vérifier la durée, le nombre maximal d'événements, la fréquence d'enregistrement et l'état initial.
2. Calculer toutes les propensions et leur somme.
3. Arrêter la simulation si aucune réaction n'est possible.
4. Tirer le temps d'attente exponentiel.
5. Arrêter si le prochain événement aurait lieu après `t_max`.
6. Sélectionner une réaction selon sa propension relative.
7. Mettre à jour l'état et incrémenter le nombre d'événements.
8. Enregistrer l'état selon le paramètre `record_every`.

La fonction renvoie un objet `SimulationResult`, qui contient les temps enregistrés, les tableaux de populations, le nombre d'événements exécutés et la raison de l'arrêt.

### 4. `ensemble.py` — calculer la moyenne de plusieurs trajectoires

Une trajectoire SSA est stochastique : plusieurs simulations ayant les mêmes conditions initiales peuvent produire des trajectoires différentes. La fonction `simulate_ensemble(...)` lance plusieurs simulations indépendantes avec des graines dérivées d'un objet NumPy `SeedSequence`.

Chaque trajectoire est évaluée sur une grille de temps commune en utilisant une représentation en escalier continue à droite, adaptée à l'évolution constante par morceaux des populations entre deux événements. La fonction renvoie :

- la grille temporelle commune ;
- la population moyenne de chaque espèce à chaque point de la grille.

La moyenne d'ensemble estime la population attendue ; elle ne correspond pas à une trajectoire déterministe suivie par chaque simulation individuelle.

### 5. `plotting.py` — visualiser les résultats

- `plot_trajectory(...)` trace chaque espèce sous forme de fonction en escalier, ce qui représente les populations constantes entre les événements.
- `plot_means(...)` trace les courbes de populations moyennes renvoyées par `simulate_ensemble`.

Les deux fonctions peuvent enregistrer la figure avec `save_path` et renvoient l'objet figure et les axes Matplotlib.

### 6. `__init__.py` — interface publique du package

Ce fichier expose les principales classes et fonctions pour permettre des imports directs :

```python
from stochchem import Reaction, ReactionNetwork, SimulationResult, simulate, simulate_ensemble
```

### 7. `pyproject.toml` — configuration du package

Ce fichier définit le système de construction, les métadonnées du package, la version minimale de Python, les dépendances à l'exécution, les dépendances de développement optionnelles, l'organisation du code source et la configuration de pytest.

### 8. `tests/test_simulator.py` — tests de non-régression

Les tests vérifient certains comportements attendus des propensions et des résultats de simulation. Ils permettent de détecter des régressions lorsque l'implémentation évolue.

## Résultats d'une simulation

Un objet `SimulationResult` expose les attributs suivants :

| Attribut | Signification |
|---|---|
| `result.time` | Temps auxquels les états ont été enregistrés |
| `result.populations` | Dictionnaire associant chaque espèce à son tableau de populations |
| `result["A"]` | Accès direct au tableau de populations enregistrées pour A |
| `result["t"]` | Accès direct au tableau des temps enregistrés |
| `result.events` | Nombre d'événements réactionnels exécutés |
| `result.stopped_by` | Raison de l'arrêt : `t_max`, `no_enabled_reactions` ou `max_events` |

Le paramètre `record_every` contrôle la fréquence de stockage, et non la fréquence des réactions : l'algorithme simule toujours chaque événement. L'état initial et le dernier état simulé sont conservés.

Exemple de simulation d'ensemble :

```python
from stochchem import Reaction, ReactionNetwork, simulate_ensemble
from stochchem.plotting import plot_means

network = ReactionNetwork([
    Reaction({"A": 1}, {"B": 1}, rate=0.5, name="A -> B")
])

time, means = simulate_ensemble(
    network,
    initial_state={"A": 100, "B": 0},
    t_max=10.0,
    n_simulations=500,
    n_points=201,
    seed=123,
)

plot_means(time, means, title="Moyenne d'ensemble : A -> B")
```

## Hypothèses et limites scientifiques

- Le modèle représente des populations entières de molécules dans un système homogène et bien mélangé.
- Les réactions sont simulées comme des événements stochastiques discrets avec la méthode directe SSA.
- Les propensions suivent la convention combinatoire présentée plus haut.
- Les tests actuels ne couvrent qu'un petit ensemble de types de réactions.
- L'exemple de Lotka fixe la population du réservoir au lieu de la simuler.
- La version actuelle ne prend pas en charge la diffusion spatiale, les compartiments, les réactions retardées, l'inférence de paramètres ni la conversion automatique de constantes cinétiques macroscopiques.
- Pour un usage scientifique, il faut vérifier les unités et les conventions de taux, tester les lois de conservation lorsqu'elles s'appliquent, comparer les systèmes simples à des résultats analytiques et évaluer la convergence des moyennes d'ensemble.

## Auteur

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)
