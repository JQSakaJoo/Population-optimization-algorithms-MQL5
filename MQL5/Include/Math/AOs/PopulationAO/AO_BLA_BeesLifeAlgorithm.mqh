//+------------------------------------------------------------------+
//|                                                      ProjectName |
//|                                      Copyright 2020, CompanyName |
//|                                       http://www.companyname.net |
//+------------------------------------------------------------------+
#include "#C_AO.mqh"

//+------------------------------------------------------------------+
//| Bees Life Algorithm (BLA)                                        |
//+------------------------------------------------------------------+
class C_AO_BLA : public C_AO
  {
public:
                    ~C_AO_BLA() {}
                     C_AO_BLA()
     {
      ao_name = "BLA";
      ao_desc = "Bees Life Algorithm";
      ao_link = "https://www.mql5.com/ru/articles/26339";

      popSize     = 150;    // N = 1 + D + W
      dronesNum   = 7;     // D, число трутней
      bestRegions = 4;     // B, число лучших регионов
      fBest       = 3;     // FBest, фуражиров на каждый из B лучших регионов
      pCross      = 0.9;   // Pc, вероятность скрещивания
      pMut        = 1.0;   // Pm, вероятность мутации потомка          [адапт.]
      nghRadius   = 0.05;  // радиус окрестности, доля диапазона       [адапт.]

      ArrayResize(params, 7);
      params [0].name = "popSize";
      params [0].val = popSize;
      params [1].name = "dronesNum";
      params [1].val = dronesNum;
      params [2].name = "bestRegions";
      params [2].val = bestRegions;
      params [3].name = "fBest";
      params [3].val = fBest;
      params [4].name = "pCross";
      params [4].val = pCross;
      params [5].name = "pMut";
      params [5].val = pMut;
      params [6].name = "nghRadius";
      params [6].val = nghRadius;
     }

   void               SetParams()
     {
      popSize     = (int)params [0].val;
      dronesNum   = (int)params [1].val;
      bestRegions = (int)params [2].val;
      fBest       = (int)params [3].val;
      pCross      = params [4].val;
      pMut        = params [5].val;
      nghRadius   = params [6].val;

      //--- матка + хотя бы один трутень + хотя бы один рабочий
      if(popSize < 3)
         popSize = 3;
      if(dronesNum < 1)
         dronesNum = 1;
      if(dronesNum > popSize - 2)
         dronesNum = popSize - 2;

      int w = popSize - 1 - dronesNum;
      if(bestRegions < 0)
         bestRegions = 0;
      if(bestRegions > w)
         bestRegions = w;

      //--- фуражиров на лучшие регионы не больше, чем всего фуражиров
      if(fBest < 1)
         fBest = 1;
      if(bestRegions > 0 && bestRegions * fBest > popSize)
         fBest = popSize / bestRegions;

      if(pCross < 0.0)
         pCross = 0.0;
      if(pCross > 1.0)
         pCross = 1.0;
      if(pMut < 0.0)
         pMut = 0.0;
      if(pMut > 1.0)
         pMut = 1.0;
      if(nghRadius < 0.0)
         nghRadius = 0.0;

      params [0].val = popSize;
      params [1].val = dronesNum;
      params [2].val = bestRegions;
      params [3].val = fBest;
      params [4].val = pCross;
      params [5].val = pMut;
      params [6].val = nghRadius;
     }

   bool               Init(const double &rangeMinP  [],
                           const double &rangeMaxP  [],
                           const double &rangeStepP [],
                           const int     epochsP = 0);

   void               Moving();
   void               Revision();

   //----------------------------------------------------------------
   int                dronesNum;    // D
   int                bestRegions;  // B
   int                fBest;        // FBest
   double             pCross;       // Pc
   double             pMut;         // Pm
   double             nghRadius;    // радиус окрестности

private:
   int                workersNum;   // W = N - 1 - D
   bool               forage;       // true — текущая эпоха: добыча корма
   bool               nextForage;   // фаза следующей эпохи

   S_AO_Agent         queen;
   S_AO_Agent         drones  [];
   S_AO_Agent         workers [];
   S_AO_Agent         brood   [];   // отсортированный расплод
   S_AO_Agent         pool    [];   // пул отбора
   S_AO_Agent         poolT   [];   // буфер сортировки

   int                regCnt  [];   // фуражиров в регионе r
   int                regOf   [];   // регион фуражира k

   void               CopyAgent(S_AO_Agent &dst, const S_AO_Agent &src);
   void               AssignRoles();

   void               MovingReproduction();
   void               MovingForaging();
   void               RevisionReproduction();
   void               RevisionForaging();

   void               Mate(int n, int d);
   void               Mutate(int i);
  };
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                              Init                                |
//+------------------------------------------------------------------+
bool C_AO_BLA::Init(const double &rangeMinP  [],
                    const double &rangeMaxP  [],
                    const double &rangeStepP [],
                    const int     epochsP = 0)
  {
   if(!StandardInit(rangeMinP, rangeMaxP, rangeStepP))
      return false;

   workersNum = popSize - 1 - dronesNum;
   forage     = false;
   nextForage = false;

//--- f = -DBL_MAX у матки, трутней и рабочих после Init: стартовая
//--- популяция проходит RevisionReproduction как расплод и получает
//--- касты ровно по шагу 2, без отдельной ветки
   queen.Init(coords);

   ArrayResize(drones,  dronesNum);
   ArrayResize(workers, workersNum);
   ArrayResize(brood,   popSize);
   for(int i = 0; i < dronesNum;  i++)
      drones  [i].Init(coords);
   for(int i = 0; i < workersNum; i++)
      workers [i].Init(coords);
   for(int i = 0; i < popSize;    i++)
      brood   [i].Init(coords);

   int poolSize = popSize;
   if(2 * dronesNum  > poolSize)
      poolSize = 2 * dronesNum;
   if(2 * workersNum > poolSize)
      poolSize = 2 * workersNum;

   ArrayResize(pool,  poolSize);
   ArrayResize(poolT, poolSize);
   for(int i = 0; i < poolSize; i++)
     {
      pool  [i].Init(coords);
      poolT [i].Init(coords);
     }

//--- распределение N фуражиров по W регионам                    [адапт.]
//--- B лучших регионов получают по FBest, остаток делится поровну
//--- между остальными (FOther выводится из N, а не задаётся)
   ArrayResize(regCnt, workersNum);
   ArrayResize(regOf,  popSize);
   ArrayInitialize(regCnt, 0);

   int rest = popSize;
   for(int r = 0; r < bestRegions; r++)
     {
      regCnt [r] = fBest;
      rest -= fBest;
     }

   int others = workersNum - bestRegions;
   for(int j = 0; rest > 0; j++, rest--)
     {
      if(others > 0)
         regCnt [bestRegions + j % others]++;
      else
         regCnt [j % workersNum]++;
     }

   return true;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| копия координат и приспособленности без перераспределения памяти |
//+------------------------------------------------------------------+
void C_AO_BLA::CopyAgent(S_AO_Agent &dst, const S_AO_Agent &src)
  {
   ArrayCopy(dst.c, src.c, 0, 0, coords);
   dst.f = src.f;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| шаги 2 и 12: pool[0..N-1] отсортирован -> матка, трутни, рабочие |
//+------------------------------------------------------------------+
void C_AO_BLA::AssignRoles()
  {
   CopyAgent(queen, pool [0]);
   for(int j = 0; j < dronesNum;  j++)
      CopyAgent(drones  [j], pool [1 + j]);
   for(int j = 0; j < workersNum; j++)
      CopyAgent(workers [j], pool [1 + dronesNum + j]);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| мутация: с вероятностью Pm одна случайная координата получает    |
//| новое равномерное значение. Аналог перестановки двух задач       |
//| в оригинале — одно изменение на потомка                  [адапт.]|
//+------------------------------------------------------------------+
void C_AO_BLA::Mutate(int i)
  {
   if(u.RNDprobab() < pMut)
     {
      int k = u.RNDminusOne(coords);
      a [i].c [k] = u.RNDfromCI(rangeMin [k], rangeMax [k]);
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| спаривание матки с трутнем d: двухточечное скрещивание,          |
//| потомки пишутся в a[n] и a[n+1] (второй — если есть место)       |
//| без скрещивания потомки — копии родителей, как в оригинале       |
//+------------------------------------------------------------------+
void C_AO_BLA::Mate(int n, int d)
  {
   bool second = n + 1 < popSize;

   ArrayCopy(a [n].c, queen.c, 0, 0, coords);
   if(second)
      ArrayCopy(a [n + 1].c, drones [d].c, 0, 0, coords);

   if(u.RNDprobab() < pCross)
     {
      //--- отрезок [p1; p2) меняется местами, p1 < p2 <= coords
      int p1 = u.RNDminusOne(coords);
      int p2 = u.RNDintInRange(p1 + 1, coords);

      for(int k = p1; k < p2; k++)
        {
         a [n].c [k] = drones [d].c [k];
         if(second)
            a [n + 1].c [k] = queen.c [k];
        }
     }

   Mutate(n);
   if(second)
      Mutate(n + 1);

   for(int k = 0; k < coords; k++)
     {
      a [n].c [k] = u.SeInDiSp(a [n].c [k], rangeMin [k], rangeMax [k], rangeStep [k]);
      if(second)
         a [n + 1].c [k] = u.SeInDiSp(a [n + 1].c [k], rangeMin [k], rangeMax [k], rangeStep [k]);
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| шаг 4: матка спаривается со случайными трутнями до N потомков    |
//+------------------------------------------------------------------+
void C_AO_BLA::MovingReproduction()
  {
   for(int n = 0; n < popSize; n += 2)
      Mate(n, u.RNDminusOne(dronesNum));
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| шаги 9-10: регион r получает regCnt[r] фуражиров, равномерно     |
//| в кубе ±nghRadius*диапазон                               [адапт.]|
//| шаг 9 (сортировка рабочих) уже выполнен: после шага 8 рабочие    |
//| упорядочены по убыванию f, между шагами 8 и 9 f не меняется      |
//+------------------------------------------------------------------+
void C_AO_BLA::MovingForaging()
  {
   int    k = 0;
   double x;

   for(int r = 0; r < workersNum; r++)
     {
      for(int j = 0; j < regCnt [r]; j++)
        {
         regOf [k] = r;
         for(int c = 0; c < coords; c++)
           {
            x = workers [r].c [c] + u.RNDfromCI(-1.0, 1.0) * nghRadius * (rangeMax [c] - rangeMin [c]);
            a [k].c [c] = u.SeInDiSp(x, rangeMin [c], rangeMax [c], rangeStep [c]);
           }
         k++;
        }
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                            Moving                                |
//+------------------------------------------------------------------+
void C_AO_BLA::Moving()
  {
//--- шаг 1: стартовая популяция
   if(!revision)
     {
      for(int i = 0; i < popSize; i++)
         for(int c = 0; c < coords; c++)
            a [i].c [c] = u.SeInDiSp(u.RNDfromCI(rangeMin [c], rangeMax [c]), rangeMin [c], rangeMax [c], rangeStep [c]);

      forage   = false;   // стартовая популяция отбирается как расплод (шаг 2)
      revision = true;
      return;
     }

//--- чередование фаз: размножение, добыча корма, размножение, ...
   forage     = nextForage;
   nextForage = !nextForage;

   if(!forage)
      MovingReproduction();
   else
      MovingForaging();
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| шаги 5-8                                                         |
//| broods[0] выбывает, если он не лучше матки — буквальное          |
//| прочтение "D fittest following broods"                           |
//+------------------------------------------------------------------+
void C_AO_BLA::RevisionReproduction()
  {
//--- шаг 5
   for(int i = 0; i < popSize; i++)
      CopyAgent(brood [i], a [i]);
   u.Sorting(brood, poolT, popSize);

//--- шаг 6
   if(brood [0].f > queen.f)
      CopyAgent(queen, brood [0]);

//--- шаг 7: D лучших из (трутни + brood[1..D])
   for(int j = 0; j < dronesNum; j++)
     {
      CopyAgent(pool [j],             drones [j]);
      CopyAgent(pool [dronesNum + j], brood  [1 + j]);
     }
   u.Sorting(pool, poolT, 2 * dronesNum);
   for(int j = 0; j < dronesNum; j++)
      CopyAgent(drones [j], pool [j]);

//--- шаг 8: W лучших из (рабочие + brood[D+1..D+W])
   for(int j = 0; j < workersNum; j++)
     {
      CopyAgent(pool [j],              workers [j]);
      CopyAgent(pool [workersNum + j], brood   [1 + dronesNum + j]);
     }
   u.Sorting(pool, poolT, 2 * workersNum);
   for(int j = 0; j < workersNum; j++)
      CopyAgent(workers [j], pool [j]);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| шаги 11-12                                                       |
//| лучшая пчела региона (сам рабочий входит в сравнение) заменяет   |
//| рабочего, если она лучше; затем роли назначаются заново          |
//+------------------------------------------------------------------+
void C_AO_BLA::RevisionForaging()
  {
//--- шаг 11
   for(int k = 0; k < popSize; k++)
     {
      int r = regOf [k];
      if(a [k].f > workers [r].f)
         CopyAgent(workers [r], a [k]);
     }

//--- шаг 12
   CopyAgent(pool [0], queen);
   for(int j = 0; j < dronesNum;  j++)
      CopyAgent(pool [1 + j], drones [j]);
   for(int j = 0; j < workersNum; j++)
      CopyAgent(pool [1 + dronesNum + j], workers [j]);

   u.Sorting(pool, poolT, popSize);
   AssignRoles();
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                           Revision                               |
//+------------------------------------------------------------------+
void C_AO_BLA::Revision()
  {
   for(int i = 0; i < popSize; i++)
     {
      if(a [i].f > fB)
        {
         fB = a [i].f;
         ArrayCopy(cB, a [i].c, 0, 0, coords);
        }
     }

   if(!forage)
      RevisionReproduction();
   else
      RevisionForaging();
  }
//+------------------------------------------------------------------+