//+------------------------------------------------------------------+
//|                                                         C_AO_BMO |
//|                                  Copyright 2007-2026, Andrey Dik |
//|                                https://www.mql5.com/ru/users/joo |
//+------------------------------------------------------------------+

#include "#C_AO.mqh"

//+------------------------------------------------------------------+
//|                                                                  |
//+------------------------------------------------------------------+
class C_AO_BMO : public C_AO
  {
public:
                    ~C_AO_BMO() {}
                     C_AO_BMO()
     {
      ao_name = "BMO";
      ao_desc = "Bird Mating Optimizer";
      ao_link = "https://www.mql5.com/ru/articles/26188";

      popSize = 10;      // размер общества
      pPart   = 0.05;    // доля партеногенетических самок
      pPandr  = 0.05;    // доля полиандрических самок
      pMono   = 0.50;    // доля моногамных самцов
      pPolyg  = 0.30;    // доля полигинных самцов (остаток — промискуитетные)
      nm      = 3;       // число партнёров у POLYG и PANDR
      pMut    = 0.8;     // вероятность мутации одного гена после спаривания
      mu      = 0.001;   // шаг партеногенеза
      wMax    = 2.5;     // вес притяжения к партнёрам в начале
      wMin    = 0.25;    // вес притяжения к партнёрам в конце
      mcfpMin = 0.1;     // порог мутации партеногенеза в начале
      mcfpMax = 0.9;     // порог мутации партеногенеза в конце

      ArrayResize(params, 12);
      params [0].name  = "popSize";
      params [0].val  = popSize;
      params [1].name  = "pPart";
      params [1].val  = pPart;
      params [2].name  = "pPandr";
      params [2].val  = pPandr;
      params [3].name  = "pMono";
      params [3].val  = pMono;
      params [4].name  = "pPolyg";
      params [4].val  = pPolyg;
      params [5].name  = "nm";
      params [5].val  = nm;
      params [6].name  = "pMut";
      params [6].val  = pMut;
      params [7].name  = "mu";
      params [7].val  = mu;
      params [8].name  = "wMax";
      params [8].val  = wMax;
      params [9].name  = "wMin";
      params [9].val  = wMin;
      params [10].name = "mcfpMin";
      params [10].val = mcfpMin;
      params [11].name = "mcfpMax";
      params [11].val = mcfpMax;
     }

   void               SetParams()
     {
      popSize = (int)params [0].val;
      pPart   = params [1].val;
      pPandr  = params [2].val;
      pMono   = params [3].val;
      pPolyg  = params [4].val;
      nm      = (int)params [5].val;
      pMut    = params [6].val;
      mu      = params [7].val;
      wMax    = params [8].val;
      wMin    = params [9].val;
      mcfpMin = params [10].val;
      mcfpMax = params [11].val;

      if(popSize < 5)
         popSize = 5;
      if(nm < 1)
         nm = 1;
      if(pMut < 0.0)
         pMut = 0.0;
      if(pMut > 1.0)
         pMut = 1.0;

      params [0].val = popSize;
      params [5].val = nm;
      params [6].val = pMut;
     }

   bool               Init(const double &rangeMinP  [],
                           const double &rangeMaxP  [],
                           const double &rangeStepP [],
                           const int     epochsP = 0);

   void               Moving();
   void               Revision();

   //----------------------------------------------------------------
   double             pPart;
   double             pPandr;
   double             pMono;
   double             pPolyg;
   int                nm;
   double             pMut;
   double             mu;
   double             wMax;
   double             wMin;
   double             mcfpMin;
   double             mcfpMax;

private:
   S_AO_Agent         p     [];   // общество (родители)
   S_AO_Agent         pTemp [];   // буфер сортировки
   bool               used  [];   // отметки выбранных партнёров
   int                sel   [];   // индексы выбранных партнёров

   int                epochs;
   int                epochNow;
   double             z;          // состояние логистической карты

   int                n1, n2, n3, n4, n5;  // размеры групп
   int                nF, nM;              // число самок и самцов

   void               ComputeGroups();
   double             ChaosNext();
   int                PickPartners(int start, int m, int cnt);
   void               Mate(int i, int start, int m, int cnt, double w);
   void               Parthenogenesis(int i, double mcfp);
   void               FinishBrood(int i);
  };
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                              Init                                |
//+------------------------------------------------------------------+
bool C_AO_BMO::Init(const double &rangeMinP  [],
                    const double &rangeMaxP  [],
                    const double &rangeStepP [],
                    const int     epochsP = 0)
  {
   if(!StandardInit(rangeMinP, rangeMaxP, rangeStepP))
      return false;

   ArrayResize(p,     popSize);
   ArrayResize(pTemp, popSize);
   for(int i = 0; i < popSize; i++)
     {
      p     [i].Init(coords);
      pTemp [i].Init(coords);
     }

   ArrayResize(used, popSize);
   ArrayResize(sel,  popSize);

   ComputeGroups();

   epochs   = epochsP > 0 ? epochsP : 1;
   epochNow = 0;

   z = 0.0;
   ChaosNext();   // при z вне (0;1) карта инициализируется случайно

   return true;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| размеры групп по долям; промискуитетные — остаток                |
//+------------------------------------------------------------------+
void C_AO_BMO::ComputeGroups()
  {
   n1 = (int)MathMax(1, MathRound(popSize * pPart));
   n2 = (int)MathMax(1, MathRound(popSize * pPandr));
   n3 = (int)MathMax(1, MathRound(popSize * pMono));
   n4 = (int)MathMax(0, MathRound(popSize * pPolyg));
   n5 = popSize - n1 - n2 - n3 - n4;

   if(n5 < 0)
     {
      n4 += n5;
      if(n4 < 0)
        {
         n3 += n4;
         n4  = 0;
        }
      n5 = 0;
     }

   nF = n1 + n2;
   nM = popSize - nF;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| логистическая карта z = 4z(1-z)                                  |
//| конечная точность double может свалить карту в 0 или в           |
//| неподвижную точку 0.75 — тогда состояние задаётся заново         |
//+------------------------------------------------------------------+
double C_AO_BMO::ChaosNext()
  {
   z = 4.0 * z * (1.0 - z);

   while(z <= 1e-10 || z >= 1.0 - 1e-10 ||
         fabs(z - 0.25) < 1e-10 || fabs(z - 0.5) < 1e-10 || fabs(z - 0.75) < 1e-10)
      z = u.RNDprobab();

   return z;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| выбор cnt разных партнёров ранговой рулеткой из диапазона        |
//| p[start .. start+m-1]; вес k-го по рангу = m - k                 |
//| результат в sel[0 .. cnt-1], возвращает число выбранных          |
//+------------------------------------------------------------------+
int C_AO_BMO::PickPartners(int start, int m, int cnt)
  {
   if(cnt > m)
      cnt = m;

   for(int k = 0; k < m; k++)
      used [k] = false;

   for(int s = 0; s < cnt; s++)
     {
      double total = 0.0;
      for(int k = 0; k < m; k++)
         if(!used [k])
            total += m - k;

      double r    = u.RNDprobab() * total;
      double acc  = 0.0;
      int    pick = -1;

      for(int k = 0; k < m; k++)
        {
         if(used [k])
            continue;
         pick = k;               // последний свободный — на случай r == total
         acc += m - k;
         if(r <= acc)
            break;
        }

      used [pick] = true;
      sel  [s]    = start + pick;
     }

   return cnt;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| спаривание: b = x + w * Σ r_j ⊙ (x_j − x), затем мутация гена    |
//| cnt = 1 — моногамия и промискуитет, cnt = nm — POLYG и PANDR     |
//+------------------------------------------------------------------+
void C_AO_BMO::Mate(int i, int start, int m, int cnt, double w)
  {
   cnt = PickPartners(start, m, cnt);

   for(int k = 0; k < coords; k++)
     {
      double sum = 0.0;
      for(int j = 0; j < cnt; j++)
         sum += u.RNDprobab() * (p [sel [j]].c [k] - p [i].c [k]);

      a [i].c [k] = p [i].c [k] + w * sum;
     }

   if(u.RNDprobab() < pMut)
     {
      int c = u.RNDminusOne(coords);
      a [i].c [c] = u.RNDfromCI(rangeMin [c], rangeMax [c]);
     }

   FinishBrood(i);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| партеногенез: b(k) = x(k) + mu * (r2 − r3) * x(k), если r1 > mcfp|
//+------------------------------------------------------------------+
void C_AO_BMO::Parthenogenesis(int i, double mcfp)
  {
   for(int k = 0; k < coords; k++)
     {
      double x = p [i].c [k];
      if(u.RNDprobab() > mcfp)
         x += mu * (u.RNDprobab() - u.RNDprobab()) * x;

      a [i].c [k] = x;
     }

   FinishBrood(i);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| выход за границу — случайное значение в диапазоне, затем шаг     |
//+------------------------------------------------------------------+
void C_AO_BMO::FinishBrood(int i)
  {
   for(int k = 0; k < coords; k++)
     {
      if(a [i].c [k] < rangeMin [k] || a [i].c [k] > rangeMax [k])
         a [i].c [k] = u.RNDfromCI(rangeMin [k], rangeMax [k]);

      a [i].c [k] = u.SeInDiSp(a [i].c [k], rangeMin [k], rangeMax [k], rangeStep [k]);
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                            Moving                                |
//+------------------------------------------------------------------+
void C_AO_BMO::Moving()
  {
//--- первый прогон: стартовое общество
   if(!revision)
     {
      for(int i = 0; i < popSize; i++)
         for(int c = 0; c < coords; c++)
            a [i].c [c] = u.SeInDiSp(u.RNDfromCI(rangeMin [c], rangeMax [c]), rangeMin [c], rangeMax [c], rangeStep [c]);
      
      revision = true;
      return;
     }

//--- расписания параметров
   double t = (double)epochNow / epochs;
   if(t > 1.0)
      t = 1.0;

   double w    = wMax    - (wMax    - wMin)    * t;
   double mcfp = mcfpMin + (mcfpMax - mcfpMin) * t;

//--- птенцы: группа определяется рангом родителя p[i]
   int bPandr = n1;
   int bMono  = nF;
   int bPolyg = nF + n3;
   int bProm  = nF + n3 + n4;

   for(int i = 0; i < popSize; i++)
     {
      if(i < bPandr)
         Parthenogenesis(i, mcfp);                 // PART
      else
         if(i < bMono)
            Mate(i, nF, nM, nm, w);                // PANDR — самцы
         else
            if(i < bPolyg)
               Mate(i, 0, nF, 1, w);               // MONO  — одна самка
            else
               if(i < bProm)
                  Mate(i, 0, nF, nm, w);           // POLYG — nm самок
               else
                  Mate(i, 0, nF, 1, w);            // PROM  — одна самка
     }

   epochNow++;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                           Revision                               |
//+------------------------------------------------------------------+
void C_AO_BMO::Revision()
  {
//--- глобально лучший
   for(int i = 0; i < popSize; i++)
     {
      if(a [i].f > fB)
        {
         fB = a [i].f;
         ArrayCopy(cB, a [i].c, 0, 0, coords);
        }
     }

//--- птенец заменяет родителя, если лучше; на старте общество = a
   for(int i = 0; i < popSize; i++)
     {
      if(a [i].f > p [i].f)
        {
         p [i].f = a [i].f;
         ArrayCopy(p [i].c, a [i].c, 0, 0, coords);
        }
     }

//--- ранжирование: лучшие первыми
   u.Sorting(p, pTemp, popSize);

//--- худшие n5 удаляются, на их место — новые из хаотической карты;
//--- f = -DBL_MAX: птенец такой особи на следующем шаге будет принят
   for(int i = popSize - n5; i < popSize; i++)
     {
      for(int c = 0; c < coords; c++)
         p [i].c [c] = u.SeInDiSp(rangeMin [c] + ChaosNext() * (rangeMax [c] - rangeMin [c]),
                                  rangeMin [c], rangeMax [c], rangeStep [c]);
      p [i].f = -DBL_MAX;
     }
  }
//+------------------------------------------------------------------+