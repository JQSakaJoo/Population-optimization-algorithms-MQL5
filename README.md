<p align="center">
  <img src="assets/banner.jpg" alt="Population Optimization Algorithms for MQL5 and MetaTrader 5" width="100%">
</p>

<p align="center">
  <a href="#algorithms"><img src="https://img.shields.io/badge/algorithms-123-1f6feb?style=flat-square" alt="123 algorithms"></a>
  <a href="https://www.mql5.com/en/users/joo/publications"><img src="https://img.shields.io/badge/articles-mql5.com-f2a900?style=flat-square" alt="Articles on mql5.com"></a>
  <img src="https://img.shields.io/badge/MetaTrader-5-2da44e?style=flat-square" alt="MetaTrader 5">
  <a href="LICENSE"><img src="https://img.shields.io/github/license/JQSakaJoo/Population-optimization-algorithms-MQL5?style=flat-square&color=8250df" alt="License: BSD 3-Clause"></a>
  <a href="https://github.com/JQSakaJoo/Population-optimization-algorithms-MQL5/commits"><img src="https://img.shields.io/github/last-commit/JQSakaJoo/Population-optimization-algorithms-MQL5?style=flat-square" alt="Last commit"></a>
  <a href="https://github.com/JQSakaJoo/Population-optimization-algorithms-MQL5/stargazers"><img src="https://img.shields.io/github/stars/JQSakaJoo/Population-optimization-algorithms-MQL5?style=flat-square" alt="GitHub stars"></a>
  <a href="https://t.me/+vazsAAcney4zYmZi"><img src="https://img.shields.io/badge/Telegram-join%20the%20group-26a5e4?style=flat-square&logo=telegram&logoColor=white" alt="Telegram group"></a>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> &nbsp;|&nbsp;
  <a href="#how-it-works">How it works</a> &nbsp;|&nbsp;
  <a href="#test-stand">Test stand</a> &nbsp;|&nbsp;
  <a href="#rating">Rating</a> &nbsp;|&nbsp;
  <a href="#algorithms">Algorithms</a> &nbsp;|&nbsp;
  <a href="#community">Community</a>
</p>

This is a library of 123 population-based optimization algorithms written in pure MQL5. All of them share one base class, so you can switch from one algorithm to another by changing a single line, and all of them are measured on the same test stand.

- **No dependencies.** Only `.mqh` files, no DLLs.
- **Any fitness function.** The library proposes parameter sets, you return a number for each set, the larger the better.
- **Three kinds of algorithms.** Originals by their authors, 26 improved modifications marked **M**, and 12 algorithms of the author's own design marked **joo**.
- **An article for each algorithm.** The idea, the code and the test results are explained on [mql5.com](https://www.mql5.com/en/users/joo/publications).

## Quick start

**1. Get the files**

```bash
git clone https://github.com/JQSakaJoo/Population-optimization-algorithms-MQL5.git
```

**2. Copy the `MQL5` folder** into the data folder of your terminal. To open it, choose *File → Open Data Folder* in MetaTrader 5.

**3. Optimize your function**

```cpp
#include <Math\AOs\PopulationAO\#C_AO_enum.mqh>

input E_AO AlgorithmP = AO_ANS;          // any algorithm of the library

void OnStart ()
{
  const int budget = 10000;              // fitness function calls
  const int params = 10;                 // number of parameters to optimize

  double rangeMin [], rangeMax [], rangeStep [];
  ArrayResize (rangeMin,  params);  ArrayInitialize (rangeMin,  -10.0);
  ArrayResize (rangeMax,  params);  ArrayInitialize (rangeMax,   10.0);
  ArrayResize (rangeStep, params);  ArrayInitialize (rangeStep,   0.0);  // 0: continuous

  C_AO *ao = SelectAO (AlgorithmP);
  if (ao == NULL) return;

  ao.SetParams ();
  int epochs = budget / (int)ao.params [0].val; // params [0] is the population size

  if (ao.Init (rangeMin, rangeMax, rangeStep, epochs))
  {
    for (int e = 0; e < epochs; e++)
    {
      ao.Moving ();                             // new parameter sets
      for (int i = 0; i < ArraySize (ao.a); i++)
        ao.a [i].f = Fitness (ao.a [i].c);      // your function
      ao.Revision ();                           // update the best solution
    }

    Print (ao.GetName (), ": ", ao.fB);
    ArrayPrint (ao.cB);                         // the best parameters found
  }

  delete ao;
}

double Fitness (const double &x [])             // maximum 0 at x = 0
{
  double sum = 0.0;
  for (int i = 0; i < ArraySize (x); i++) sum -= x [i] * x [i];
  return sum;
}
```

A ready script with comments: [`Simple use of population optimization algorithms.mq5`](MQL5/Scripts/Testing%20AOs/Simple%20use%20of%20population%20optimization%20algorithms.mq5).

> [!TIP]
> The algorithms search for the **maximum**. To minimize, return the value with the opposite sign.

## How it works

Each algorithm is a class derived from `C_AO`. The library never calls your function by itself, so the calculation can be anything: a formula, a neural network, a trading system run on history.

```mermaid
flowchart LR
    A["SelectAO"] --> B["Init<br>ranges, steps, epochs"]
    B --> C["Moving<br>new positions of agents"]
    C --> D["Your function<br>fills a[i].f"]
    D --> E["Revision<br>best solution, population update"]
    E -->|next epoch| C
    E -->|budget is spent| F["cB, fB<br>the result"]
```

| Member | Purpose |
|:--|:--|
| `a[i].c`, `a[i].f` | parameters proposed by agent `i` and the fitness you return for them |
| `cB`, `fB` | the best parameters found and their fitness |
| `params[]`, `SetParams()` | external parameters of the algorithm; `params[0]` is always the population size |
| `GetName()`, `GetDesc()`, `GetLink()` | short name, full name, link to the article |

## Test stand

<p align="center">
  <img src="assets/test-functions.jpg" alt="Surfaces of the Hilly, Forest and Megacity test functions" width="100%">
</p>

The three functions are different on purpose, so an advantage on one of them does not carry over to the others.

| Setting | Value |
|:--|:--|
| Dimensions | 10, 50 and 1000 parameters |
| Budget | 10 000 fitness function calls per run |
| Repeats | 10 runs, the results are averaged |
| Score | sum of 9 results (3 functions, 3 dimensions), as a percentage of the maximum |

The parameters of each algorithm were tuned by hand on this stand, by the same procedure for all. To repeat the test, run [`Test_AO_All.mq5`](MQL5/Scripts/Testing%20AOs/Test_AO_All.mq5) and choose an algorithm. The starting state of the random generator is not fixed, so the numbers differ slightly from run to run.

## Rating

The 20 best algorithms. The dashed line is a random walk (RW): a result close to it means that the algorithm hardly searches at all.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/rating-dark.svg">
    <img src="assets/rating-light.svg" alt="Bar chart: the 20 best algorithms and random walk, percent of the maximum score" width="100%">
  </picture>
</p>

| # | Algorithm | Full name | Type | % of max |
|--:|:--|:--|:-:|--:|
| 1 | [SLA](https://www.mql5.com/en/articles/26510) | Songbird Learning Algorithm | **joo** | 72.78 |
| 2 | [ANS](https://www.mql5.com/en/articles/15049) | Across Neighbourhood Search |  | 72.72 |
| 3 | [AMOm](https://www.mql5.com/en/articles/15543) | Animal Migration Optimization | M | 71.94 |
| 4 | [CLA](https://www.mql5.com/en/articles/14878) | Code Lock Algorithm | **joo** | 71.17 |
| 5 | [(P+O)ES](https://www.mql5.com/en/articles/13923) | (P+O) Evolution Strategies |  | 69.62 |
| 6 | [BMO](https://www.mql5.com/en/articles/26188) | Bird Mating Optimizer |  | 69.18 |
| 7 | [SDSm](https://www.mql5.com/en/articles/13540) | Stochastic Diffusion Search | M | 68.63 |
| 8 | [AAm](https://www.mql5.com/en/articles/15782) | Archery Algorithm | M | 66.17 |
| 9 | [SIA](https://www.mql5.com/en/articles/13870) | Simulated Isotropic Annealing | **joo** | 65.46 |
| 10 | [TETA](https://www.mql5.com/en/articles/16963) | Time Evolution Travel Algorithm | **joo** | 65.21 |

## Algorithms

All 123 algorithms with articles and source code. **joo**: designed by the author of the library. **M**: a modified, improved version. No mark: the original algorithm.

<details>
<summary><b>Show the full list</b></summary>
<br>

| # | Name | Full name | Type | Article | Code |
|--:|:--|:--|:-:|:-:|:-:|
| 1 | **SLA** | Songbird Learning Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/26510) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_SLA_SongbirdLearningAlgorithm.mqh) |
| 2 | **ANS** | Across Neighbourhood Search |  | [Read](https://www.mql5.com/en/articles/15049) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ANS_AcrossNeighbourhoodSearch.mqh) |
| 3 | **CLA(CodeLock)** | Code Lock Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/14878) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CLA_CodeLockAlgorithm.mqh) |
| 4 | **AMOm** | Animal Migration Optimization | M | [Read](https://www.mql5.com/en/articles/15543) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AMOm_AnimalMigrationOptimization.mqh) |
| 5 | **(P+O)ES** | (P+O) Evolution Strategies |  | [Read](https://www.mql5.com/en/articles/13923) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_%28P_O%29ES_Evolution_Strategies.mqh) |
| 6 | **BMO** | Bird Mating Optimizer |  | [Read](https://www.mql5.com/en/articles/26188) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BMO_BirdMatingOptimizer%20.mqh) |
| 7 | **CTA** | Comet Tail Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/14841) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CTA_CometTailAlgorithm.mqh) |
| 8 | **GEPm** | Gene Expression Programming | M | [Read](https://www.mql5.com/en/articles/26417) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_GEPm_GeneExpressionProgramming.mqh) |
| 9 | **TETA** | Time Evolution Travel Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/16963) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_TETA_TimeEvolutionTravelAlgorithm.mqh) |
| 10 | **SDSm** | Stochastic Diffusion Search | M | [Read](https://www.mql5.com/en/articles/13540) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_SDSm_StochasticDiffusionSearch.mqh) |
| 11 | **COA(Coyote)** | Coyote Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/23053) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_COA_CoyoteOptimizationAlgorithm.mqh) |
| 12 | **CSBO** | Circulatory System Based Optimization |  | [Read](https://www.mql5.com/en/articles/24504) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CSBO_CirculatorySystemBasedOptimization.mqh) |
| 13 | **BCO(Bezier)** | Bezier Curve-based Optimization |  | [Read](https://www.mql5.com/en/articles/24988) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BCO_BezierCurvebasedOptimization.mqh) |
| 14 | **ECBO** | Enhanced Colliding Bodies Optimization |  | [Read](https://www.mql5.com/en/articles/21147) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ECBO_EnhancedCollidingBodiesOptimization.mqh) |
| 15 | **BOAm(Billiards)** | Billiards Optimization Algorithm | M | [Read](https://www.mql5.com/en/articles/17325) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BOAm_BilliardsOptimizationAlgorithm.mqh) |
| 16 | **AAm** | Archery Algorithm | M | [Read](https://www.mql5.com/en/articles/15782) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AAm_ArcheryAlgorithm.mqh) |
| 17 | **ESG** | Evolution of Social Groups | **joo** | [Read](https://www.mql5.com/en/articles/14136) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ESG_Evolution_of_Social_Groups.mqh) |
| 18 | **SIA** | Simulated Isotropic Annealing | **joo** | [Read](https://www.mql5.com/en/articles/13870) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_SIA_SimulatedIsotropicAnnealing.mqh) |
| 19 | **OOAm** | Osprey Optimization Algorithm | M | [Read](https://www.mql5.com/en/articles/24779) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_OOAm_OspreyOptimizationAlgorithm.mqh) |
| 20 | **CCEm** | City Councils Evolution | M | [Read](https://www.mql5.com/en/articles/24072) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CCEm_CityCouncilsEvolution.mqh) |
| 21 | **FOA** | Forest Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/25876) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FOA_ForestOptimizationAlgorithm.mqh) |
| 22 | **FOm** | Fertilization Optimization | M | [Read](https://www.mql5.com/en/articles/26567) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FOm_FertilizationOptimization.mqh) |
| 23 | **ACA** | Andean Condor Algorithm |  | [Read](https://www.mql5.com/en/articles/22525) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ACA_AndeanCondorAlgorithm.mqh) |
| 24 | **EOm** | Extremal Optimization | M | [Read](https://www.mql5.com/en/articles/18755) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_EOm_ExtremalOptimization.mqh) |
| 25 | **BBO** | Biogeography-Based Optimization |  | [Read](https://www.mql5.com/en/articles/18354) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BBO_BiogeographyBasedOptimization.mqh) |
| 26 | **ACS** | Artificial Cooperative Search |  | [Read](https://www.mql5.com/en/articles/15004) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ACS_ArtificialCooperativeSearch.mqh) |
| 27 | **DA(Dialectical)** | Dialectical Algorithm |  | [Read](https://www.mql5.com/en/articles/16999) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DA_DialecticalAlgorithm.mqh) |
| 28 | **BHAm** | Black Hole Algorithm | M | [Read](https://www.mql5.com/en/articles/16655) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BHAm_BlackHoleAlgorithm.mqh) |
| 29 | **ASO** | Anarchic Society Optimization |  | [Read](https://www.mql5.com/en/articles/15511) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ASO_AnarchicSocietyOptimization.mqh) |
| 30 | **BLA** | Bees Life Algorithm |  | [Read](https://www.mql5.com/en/articles/26339) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BLA_BeesLifeAlgorithm.mqh) |
| 31 | **BESm** | Bald Eagle Search | M | [Read](https://www.mql5.com/en/articles/26062) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BESm_BaldEagleSearch.mqh) |
| 32 | **RFO** | Royal Flush Optimization | **joo** | [Read](https://www.mql5.com/en/articles/17063) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_RFO_RoyalFlushOptimization.mqh) |
| 33 | **AOSm** | Atomic Orbital Search | M | [Read](https://www.mql5.com/en/articles/16315) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AOSm_AtomicOrbitalSearch.mqh) |
| 34 | **TSEA** | Turtle Shell Evolution Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/14789) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_TSEA_TurtleShellEvolutionAlgorithm.mqh) |
| 35 | **BSA(Backtracking)** | Backtracking Search Algorithm |  | [Read](https://www.mql5.com/en/articles/18568) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BSA_BacktrackingSearchAlgorithm.mqh) |
| 36 | **DE** | Differential Evolution |  | [Read](https://www.mql5.com/en/articles/13781) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DE_DifferentialEvolution.mqh) |
| 37 | **FDAm** | Flow Direction Algorithm | M | [Read](https://www.mql5.com/en/articles/23731) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FDAm_FlowDirectionAlgorithm.mqh) |
| 38 | **SRA** | Successful Restaurateur Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/17380) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_SRA_SuccessfulRestaurateurAlgorithm.mqh) |
| 39 | **BO** | Bonobo Optimizer |  | [Read](https://www.mql5.com/en/articles/20245) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BO_BonoboOptimizer.mqh) |
| 40 | **CRO(Chemical)** | Chemical Reaction Optimisation |  | [Read](https://www.mql5.com/en/articles/15080) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CRO_ChemicalReactionOptimisation.mqh) |
| 41 | **CSO** | Competitive Swarm Optimizer |  | [Read](https://www.mql5.com/en/articles/21727) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CSO_CompetitiveSwarmOptimizer.mqh) |
| 42 | **BIO** | Blood Inheritance Optimization | **joo** | [Read](https://www.mql5.com/en/articles/17246) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BIO_BloodInheritanceOptimization.mqh) |
| 43 | **DOA(Dream)** | Dream Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/19177) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DOA_DreamOptimizationAlgorithm.mqh) |
| 44 | **BSA(BirdSwarm)** | Bird Swarm Algorithm |  | [Read](https://www.mql5.com/en/articles/14491) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BSA_BirdSwarmAlgorithm.mqh) |
| 45 | **BEA** | Bacterial Evolutionary Algorithm |  | [Read](https://www.mql5.com/en/articles/23232) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BEA_BacterialEvolutionaryAlgorithm.mqh) |
| 46 | **BWOm** | Beluga Whale Optimization | M | [Read](https://www.mql5.com/en/articles/22686) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BWOm_BelugaWhaleOptimization.mqh) |
| 47 | **DEA** | Dolphin Echolocation Algorithm |  | [Read](https://www.mql5.com/en/articles/18495) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DEA_DolphinEcholocationAlgorithm.mqh) |
| 48 | **HS** | Harmony Search |  | [Read](https://www.mql5.com/en/articles/12163) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_HS_HarmonySearch.mqh) |
| 49 | **BCOm(Chemotaxis)** | Bacterial Chemotaxis Optimization | M | [Read](https://www.mql5.com/en/articles/15711) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BCOm_BacterialChemotaxisOptimization.mqh) |
| 50 | **FOX** | Fox-inspired Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/25488) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FOX_FoxInspiredOptimizationAlgorithm.mqh) |
| 51 | **ABO** | African Buffalo Optimization |  | [Read](https://www.mql5.com/en/articles/16024) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ABO_AfricanBuffaloOptimization.mqh) |
| 52 | **(PO)ES** | (PO) Evolution Strategies |  | [Read](https://www.mql5.com/en/articles/13923) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_%28PO%29ES_Evolution_Strategies.mqh) |
| 53 | **FBA** | Fractal-Based Algorithm |  | [Read](https://www.mql5.com/en/articles/17458) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FBA_FractalBasedAlgorithm.mqh) |
| 54 | **DOAm(Dynastic)** | Dynastic Optimization Algorithm | M | [Read](https://www.mql5.com/en/articles/23504) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DOAm_DynasticOptimizationAlgorithm.mqh) |
| 55 | **TSm** | Tabu Search | M | [Read](https://www.mql5.com/en/articles/15654) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_TS_TabuSearch.mqh) |
| 56 | **BSO(BrainStorm)** | Brain Storm Optimization |  | [Read](https://www.mql5.com/en/articles/14622) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BSO_BrainStormOptimization.mqh) |
| 57 | **WOAm** | Whale Optimization Algorithm | M | [Read](https://www.mql5.com/en/articles/14414) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_WOA_WhaleOptimizationAlgorithm.mqh) |
| 58 | **AEFA** | Artificial Electric Field Algorithm |  | [Read](https://www.mql5.com/en/articles/15162) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AEFA_ArtificialElectricFieldAlgorithm.mqh) |
| 59 | **AEO** | Artificial Ecosystem-based Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/16058) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AEO_ArtificialEcosystemBasedOptimization.mqh) |
| 60 | **CAm(Camel)** | Camel Algorithm | M | [Read](https://www.mql5.com/en/articles/18057) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CAm_CamelAlgorithm.mqh) |
| 61 | **FPA** | Flower Pollination Algorithm |  | [Read](https://www.mql5.com/en/articles/25138) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FPA_FlowerPollinationAlgorithm.mqh) |
| 62 | **CMAES** | Covariance Matrix Adaptation Evolution Strategy |  | [Read](https://www.mql5.com/en/articles/18227) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CMAES_CovarianceMatrixAdaptationEvolutionStrategy.mqh) |
| 63 | **DA(Duelist)** | Duelist Algorithm |  | [Read](https://www.mql5.com/en/articles/19093) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DA_DuelistAlgorithm.mqh) |
| 64 | **ECOi** | Eco-inspired Evolutionary Algorithm |  | [Read](https://www.mql5.com/en/articles/20608) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ECOi_EcoInspiredEvolutionaryAlgorithm.mqh) |
| 65 | **SOA** | Simple Optimization Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/16364) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_SOA_SimpleOptimizationAlgorithm.mqh) |
| 66 | **BOA(Bull)** | Bull Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/22390) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BOA_BullOptimizationAlgorithm.mqh) |
| 67 | **ABHA** | Artificial Bee Hive Algorithm |  | [Read](https://www.mql5.com/en/articles/15347) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ABHA_ArtificialBeehiveAlgorithm.mqh) |
| 68 | **DO** | Dandelion Optimizer |  | [Read](https://www.mql5.com/en/articles/20540) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DO_DandelionOptimizer.mqh) |
| 69 | **CLA(Learning)** | Competitive Learning Algorithm |  | [Read](https://www.mql5.com/en/articles/18857) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CLA_L_CompetitiveLearningAlgorithm.mqh) |
| 70 | **CSA(Crow)** | Crow Search Algorithm |  | [Read](https://www.mql5.com/en/articles/19669) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CSA_CrowSearchAlgorithm.mqh) |
| 71 | **ACMO** | Atmosphere Clouds Model Optimization |  | [Read](https://www.mql5.com/en/articles/15921) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ACMO_AtmosphereCloudsModelOptimization.mqh) |
| 72 | **ADAMm** | Adaptive Moment Estimation | M | [Read](https://www.mql5.com/en/articles/16443) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ADAMm_AdaptiveMomentEstimation.mqh) |
| 73 | **NBE** | Numaoka Bacterial Evolution |  | [Read](https://www.mql5.com/en/articles/23267) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_NBE_NumaokaBacterialEvolution.mqh) |
| 74 | **CryStAlm** | Crystal Structure Algorithm | M | [Read](https://www.mql5.com/en/articles/19899) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CryStAlm_CrystalStructureAlgorithm.mqh) |
| 75 | **BOA(Butterfly)** | Butterfly Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/21209) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BOA_ButterflyOptimizationAlgorithm.mqh) |
| 76 | **CoSO** | Community of Scientist Optimization |  | [Read](https://www.mql5.com/en/articles/18886) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CoSO_CommunityOfScientistOptimization.mqh) |
| 77 | **CGO** | Chaos Game Optimization |  | [Read](https://www.mql5.com/en/articles/17047) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CGO_ChaosGameOptimization.mqh) |
| 78 | **BSO(Beetle)** | Beetle Swarm Optimization |  | [Read](https://www.mql5.com/en/articles/21292) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BSO_BeetleSwarmOptimization.mqh) |
| 79 | **ATAm** | Artificial Tribe Algorithm | M | [Read](https://www.mql5.com/en/articles/16588) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ATAm_ArtificialTribeAlgorithm.mqh) |
| 80 | **FDOm** | Fitness Dependent Optimizer | M | [Read](https://www.mql5.com/en/articles/21639) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FDOm_FitnessDependentOptimizer.mqh) |
| 81 | **A3** | Artificial Atom Algorithm |  | [Read](https://www.mql5.com/en/articles/18958) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_A3_ArtificialAtomAlgorithm.mqh) |
| 82 | **ECOc** | Ecological Cycle Optimizer |  | [Read](https://www.mql5.com/en/articles/20611) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ECOc_EcologicalCycleOptimizer.mqh) |
| 83 | **CROm(CoralReefs)** | Coral Reefs Optimization | M | [Read](https://www.mql5.com/en/articles/17760) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CROm_CoralReefsOptimization.mqh) |
| 84 | **dDCA** | Deterministic Dendritic Cell Algorithm |  | [Read](https://www.mql5.com/en/articles/20430) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_dDCA_DeterministicDendriticCellAlgorithm.mqh) |
| 85 | **COBRA** | Co-Operation of Biology Related Algorithms |  | [Read](https://www.mql5.com/en/articles/23630) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_COBRA_CoOperationOfBiologyRelatedAlgorithms.mqh) |
| 86 | **GP** | Genetic Programming |  | [Read](https://www.mql5.com/en/articles/25549) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_GP_GeneticProgramming.mqh) |
| 87 | **CFO** | Central Force Optimization |  | [Read](https://www.mql5.com/en/articles/17167) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CFO_CentralForceOptimization.mqh) |
| 88 | **ASHA** | Artificial Showering Algorithm |  | [Read](https://www.mql5.com/en/articles/15980) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ASHA_ArtificialShoweringAlgorithm.mqh) |
| 89 | **ASBO** | Adaptive Social Behavior Optimization |  | [Read](https://www.mql5.com/en/articles/15329) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ASBO_AdaptiveSocialBehaviorOptimization.mqh) |
| 90 | **DSA** | Differential Search Algorithm |  | [Read](https://www.mql5.com/en/articles/20346) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DSA_DifferentialSearchAlgorithm.mqh) |
| 91 | **BIA** | Bison Algorithm |  | [Read](https://www.mql5.com/en/articles/19444) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BIA_BisonAlgorithm.mqh) |
| 92 | **AOA(Archimedes)** | Archimedes Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/22648) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AOA_ArchimedesOptimizationAlgorithm.mqh) |
| 93 | **DCA** | Dendritic Cell Algorithm |  | [Read](https://www.mql5.com/en/articles/20479) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DCA_DendriticCellAlgorithm.mqh) |
| 94 | **ES** | Eagle Strategy |  | [Read](https://www.mql5.com/en/articles/18460) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ES_EagleStrategy.mqh) |
| 95 | **BRO** | Battle Royale Optimizer |  | [Read](https://www.mql5.com/en/articles/17688) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BRO_BattleRoyaleOptimizer.mqh) |
| 96 | **EOSA** | Ebola Optimization Search Algorithm |  | [Read](https://www.mql5.com/en/articles/20932) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_EOSA_EbolaOptimizationSearchAlgorithm.mqh) |
| 97 | **FBL** | Flock by Leader |  | [Read](https://www.mql5.com/en/articles/21821) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_FBL_FlockByLeader.mqh) |
| 98 | **CSA(Circle)** | Circle Search Algorithm |  | [Read](https://www.mql5.com/en/articles/17143) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CSA_CircleSearchAlgorithm.mqh) |
| 99 | **BUZOA** | Buzzard Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/21843) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BUZOA_BuzzardOptimizationAlgorithm.mqh) |
| 100 | **DOS** | Deterministic Oscillatory Search |  | [Read](https://www.mql5.com/en/articles/18154) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DOS_DeterministicOscillatorySearch.mqh) |
| 101 | **EMA** | Exchange Market Algorithm |  | [Read](https://www.mql5.com/en/articles/18605) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_EMA_ExchangeMarketAlgorithm.mqh) |
| 102 | **COAm(Cuckoo)** | Cuckoo Optimization Algorithm | M | [Read](https://www.mql5.com/en/articles/11786) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_COAm_CuckooOptimizationAlgorithm.mqh) |
| 103 | **ECEA** | Elite Crystal Evolution Algorithm | **joo** | [Read](https://www.mql5.com/en/articles/20052) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ECEA_EliteCrystalEvolutionAlgorithm.mqh) |
| 104 | **DA(Dragonfly)** | Dragonfly Algorithm |  | [Read](https://www.mql5.com/en/articles/21310) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DA_DragonflyAlgorithm.mqh) |
| 105 | **DOA(Dingo)** | Dingo Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/19458) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DOA_DingoOptimizationAlgorithm.mqh) |
| 106 | **COA(Chaos)** | Chaos Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/16729) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_COA_ChaosOptimizationAlgorithm.mqh) |
| 107 | **BM** | Blue Monkey Algorithm |  | [Read](https://www.mql5.com/en/articles/19757) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BM_BlueMonkeyAlgorithm.mqh) |
| 108 | **BBBC** | Big Bang - Big Crunch Algorithm |  | [Read](https://www.mql5.com/en/articles/16701) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BBBC_BigBangBigCrunch.mqh) |
| 109 | **CPA** | Cyclic Parthenogenesis Algorithm |  | [Read](https://www.mql5.com/en/articles/16877) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CPA_CyclicParthenogenesisAlgorithm.mqh) |
| 110 | **CA(Cricket)** | Cricket Algorithm |  | [Read](https://www.mql5.com/en/articles/21058) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CA_CricketAlgorithm.mqh) |
| 111 | **BChimp** | Chimp Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/23132) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BChimp_ChimpOptimizationAlgorithm.mqh) |
| 112 | **ASSA** | Artificial Searching Swarm Algorithm |  | [Read](https://www.mql5.com/en/articles/21671) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ASSA_ArtificialSearchingSwarmAlgorithm.mqh) |
| 113 | **CHA** | Color Harmony Algorithm |  | [Read](https://www.mql5.com/en/articles/18132) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CHA_ColorHarmonyAlgorithm.mqh) |
| 114 | **CVO** | Corona Virus Optimization |  | [Read](https://www.mql5.com/en/articles/22887) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_CVO_CoronaVirusOptimization.mqh) |
| 115 | **ACCS** | Artificial Coronary Circulation System |  | [Read](https://www.mql5.com/en/articles/19861) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_ACCS_ArtificialCoronaryCirculationSystem.mqh) |
| 116 | **AAA** | Artificial Algae Algorithm |  | [Read](https://www.mql5.com/en/articles/15565) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AAA_ArtificialAlgaeAlgorithm.mqh) |
| 117 | **Boids** | Boids Algorithm |  | [Read](https://www.mql5.com/en/articles/14576) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_Boids_BoidsAlgorithm.mqh) |
| 118 | **GWO** | Grey Wolf Optimizer |  | [Read](https://www.mql5.com/en/articles/11785) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_GWO_GreyWolfOptimizer.mqh) |
| 119 | **AOA(Arithmetic)** | Arithmetic Optimization Algorithm |  | [Read](https://www.mql5.com/en/articles/16364) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_AOA_ArithmeticOptimizationAlgorithm.mqh) |
| 120 | **BGA** | Binary Genetic Algorithm |  | [Read](https://www.mql5.com/en/articles/14040) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_BGA_Binary_Genetic_Algorithm.mqh) |
| 121 | **RW** | Random Walk |  | [Read](https://www.mql5.com/en/articles/8122) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_RW_RandomWalk.mqh) |
| 122 | **DOAm(Dingo)** | Dingo Optimization Algorithm | M | [Read](https://www.mql5.com/en/articles/19187) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_DOAm_DingoOptimizationAlgorithm.mqh) |
| 123 | **HHO** | Harris Hawks Optimization |  | [Read](https://www.mql5.com/en/articles/21898) | [Source](MQL5/Include/Math/AOs/PopulationAO/AO_HHO_HarrisHawksOptimization.mqh) |

</details>

Some articles are not translated into English yet, their links open the Russian version.

## Project structure

```text
MQL5
├── Include/Math/AOs
│   ├── PopulationAO
│   │   ├── #C_AO.mqh              base class of all algorithms
│   │   ├── #C_AO_enum.mqh         list of algorithms and SelectAO()
│   │   └── AO_*.mqh               one file per algorithm
│   ├── TestFunctions.mqh          test functions
│   ├── TestStandFunctions.mqh     test stand
│   ├── TestStand3D.mqh            3D view of the search
│   └── Utilities.mqh              random numbers, distributions, scaling
└── Scripts/Testing AOs
    ├── Simple use of population optimization algorithms.mq5
    ├── Test_AO_All.mq5            the main test
    └── Test_AO_AntiCheat.mq5      extra check on mixed functions
```

## Community

- **Questions and discussion:** [Telegram group](https://t.me/+vazsAAcney4zYmZi) on optimization.
- **Found an error?** Open an [issue](https://github.com/JQSakaJoo/Population-optimization-algorithms-MQL5/issues).
- **Found better parameters for an algorithm?** Send them with the test results, in the group or as an issue.
- **The library was useful?** A star helps other people find it.

## Author and license

**Andrey Dik** ([joo](https://www.mql5.com/en/users/joo) on mql5.com). The code is distributed under the [BSD 3-Clause](LICENSE) license.
