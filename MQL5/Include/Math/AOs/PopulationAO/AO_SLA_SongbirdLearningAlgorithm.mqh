//+------------------------------------------------------------------+
//|                                                         C_AO_SLA |
//|                                  Copyright 2007-2026, Andrey Dik |
//|                                https://www.mql5.com/ru/users/joo |
//+------------------------------------------------------------------+
#include "#C_AO.mqh"

//+------------------------------------------------------------------+
//| особь SLA: решение + авторитет + степени правил размножения      |
//+------------------------------------------------------------------+
struct S_SLA_Agent
  {
   double            c  [];    // координаты
   double            f;        // приспособленность
   int               cnt;      // счётчик успешности (авторитет), >= 1
   double            pw [2];   // pw[0] - степень выбора донора, pw[1] - степень разброса

   void              Init(int coords)
     {
      ArrayResize(c, coords);
      f   = -DBL_MAX;
      cnt = 1;
      ArrayInitialize(pw, 1.0);
     }
  };
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|Songbird Learning Algorithm                                       |
//+------------------------------------------------------------------+
class C_AO_SLA : public C_AO
  {
public:
                    ~C_AO_SLA() {}
                     C_AO_SLA()
     {
      ao_name = "SLA";
      ao_desc = "Songbird Learning Algorithm (joo)";
      ao_link = "https://www.mql5.com/ru/articles/26510";

      popSize = 100;    // размер популяции родителей (и детей)
      p1      = 1.0;    // вероятность правила 1
      p2      = 0.01;   // вероятность правила 2
      powMin1 = 1.0;    // нижняя граница pw[0]
      powMax1 = 10.0;   // верхняя граница pw[0]
      powMin2 = 10.0;   // нижняя граница pw[1]
      powMax2 = 20.0;   // верхняя граница pw[1]

      ArrayResize(params, 7);
      params [0].name = "popSize";
      params [0].val = popSize;
      params [1].name = "p1";
      params [1].val = p1;
      params [2].name = "p2";
      params [2].val = p2;
      params [3].name = "powMin1";
      params [3].val = powMin1;
      params [4].name = "powMax1";
      params [4].val = powMax1;
      params [5].name = "powMin2";
      params [5].val = powMin2;
      params [6].name = "powMax2";
      params [6].val = powMax2;
     }

   void               SetParams()
     {
      popSize = (int)params [0].val;
      p1      = params [1].val;
      p2      = params [2].val;
      powMin1 = params [3].val;
      powMax1 = params [4].val;
      powMin2 = params [5].val;
      powMax2 = params [6].val;

      //--- донор должен отличаться от родителя: нужно минимум два родителя
      if(popSize < 2)
         popSize = 2;

      if(p1 < 0.0)
         p1 = 0.0;
      if(p1 > 1.0)
         p1 = 1.0;
      if(p2 < 0.0)
         p2 = 0.0;
      if(p2 > 1.0)
         p2 = 1.0;

      if(powMin1 < 0.01)
         powMin1 = 0.01;
      if(powMax1 < powMin1)
         powMax1 = powMin1;
      if(powMin2 < 0.01)
         powMin2 = 0.01;
      if(powMax2 < powMin2)
         powMax2 = powMin2;

      params [0].val = popSize;
      params [1].val = p1;
      params [2].val = p2;
      params [3].val = powMin1;
      params [4].val = powMax1;
      params [5].val = powMin2;
      params [6].val = powMax2;
     }

   bool               Init(const double &rangeMinP  [],
                           const double &rangeMaxP  [],
                           const double &rangeStepP [],
                           const int     epochsP = 0);

   void               Moving();
   void               Revision();

   //----------------------------------------------------------------
   double             p1;          // вероятность правила 1
   double             p2;          // вероятность правила 2
   double             powMin1;     // нижняя граница pw[0]
   double             powMax1;     // верхняя граница pw[0]
   double             powMin2;     // нижняя граница pw[1]
   double             powMax2;     // верхняя граница pw[1]

private:
   bool               parReady;    // родительская популяция сформирована

   S_SLA_Agent        par   [];    // родители, отсортированы по f
   S_SLA_Agent        pool  [];    // родители + дети для отбора
   S_SLA_Agent        poolT [];    // буфер сортировки
   bool               success [];  // ребёнок i лучше своего родителя

   void               CopyAgent(S_SLA_Agent &dst, const S_SLA_Agent &src);
   bool               SameCoords(const double &x [], const double &y []);
  };
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                              Init                                |
//+------------------------------------------------------------------+
bool C_AO_SLA::Init(const double &rangeMinP  [],
                    const double &rangeMaxP  [],
                    const double &rangeStepP [],
                    const int     epochsP = 0)
  {
   if(!StandardInit(rangeMinP, rangeMaxP, rangeStepP))
      return false;

   parReady = false;

   ArrayResize(par,     popSize);
   ArrayResize(pool,    popSize * 2);
   ArrayResize(poolT,   popSize * 2);
   ArrayResize(success, popSize);

   for(int i = 0; i < popSize; i++)
      par [i].Init(coords);
   for(int i = 0; i < popSize * 2; i++)
     {
      pool  [i].Init(coords);
      poolT [i].Init(coords);
     }

   return true;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| копия особи без перераспределения памяти                         |
//+------------------------------------------------------------------+
void C_AO_SLA::CopyAgent(S_SLA_Agent &dst, const S_SLA_Agent &src)
  {
   ArrayCopy(dst.c, src.c, 0, 0, coords);
   dst.f      = src.f;
   dst.cnt    = src.cnt;
   dst.pw [0] = src.pw [0];
   dst.pw [1] = src.pw [1];
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| совпадение двух решений по всем координатам                      |
//+------------------------------------------------------------------+
bool C_AO_SLA::SameCoords(const double &x [], const double &y [])
  {
   for(int c = 0; c < coords; c++)
      if(x [c] != y [c])
         return false;
   return true;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                            Moving                                |
//+------------------------------------------------------------------+
void C_AO_SLA::Moving()
  {
//--- стартовая популяция: равномерно по всему пространству
   if(!revision)
     {
      for(int i = 0; i < popSize; i++)
         for(int c = 0; c < coords; c++)
            a [i].c [c] = u.SeInDiSp(u.RNDfromCI(rangeMin [c], rangeMax [c]), rangeMin [c], rangeMax [c], rangeStep [c]);

      revision = true;
      return;
     }

//--- каждый родитель порождает одного ребёнка a[i] по своим степеням pw[]
   double x;
   int    idx;

   for(int i = 0; i < popSize; i++)
     {
      for(int c = 0; c < coords; c++)
        {
         x = par [i].c [c];

         //--- правило 1: координата донора, донор выбирается по степенному
         //--- закону от индекса (ближе к 0 - вероятнее), донор != родитель,
         //--- свой донор для каждой координаты
         if(u.RNDprobab() < p1)
           {
            do
              {
               idx = (int)(popSize * MathPow(u.RNDprobab(), par [i].pw [0]));
               if(idx >= popSize)
                  idx = popSize - 1;
              }
            while(idx == i);

            x = par [idx].c [c];
           }

         //--- правило 2: степенной разброс, малые сдвиги вероятнее далёких
         if(u.RNDprobab() < p2)
            x = u.PowerDistribution(x, rangeMin [c], rangeMax [c], par [i].pw [1]);

         a [i].c [c] = u.SeInDiSp(x, rangeMin [c], rangeMax [c], rangeStep [c]);
        }

      //--- ребёнок совпал с родителем: правило 2 к случайной координате без p2
      if(SameCoords(a [i].c, par [i].c))
        {
         int c = u.RNDminusOne(coords);
         x = u.PowerDistribution(a [i].c [c], rangeMin [c], rangeMax [c], par [i].pw [1]);
         a [i].c [c] = u.SeInDiSp(x, rangeMin [c], rangeMax [c], rangeStep [c]);
        }
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                           Revision                               |
//+------------------------------------------------------------------+
void C_AO_SLA::Revision()
  {
   for(int i = 0; i < popSize; i++)
     {
      if(a [i].f > fB)
        {
         fB = a [i].f;
         ArrayCopy(cB, a [i].c, 0, 0, coords);
        }
     }

//--- первая эпоха: стартовая популяция становится родительской,
//--- у всех cnt = 1 и минимальные степени; сортировка задаёт индексы
   if(!parReady)
     {
      for(int i = 0; i < popSize; i++)
        {
         ArrayCopy(par [i].c, a [i].c, 0, 0, coords);
         par [i].f      = a [i].f;
         par [i].cnt    = 1;
         par [i].pw [0] = powMin1;
         par [i].pw [1] = powMin2;
        }

      u.Sorting(par, poolT, popSize);

      parReady = true;
      return;
     }

//--- сравнение ребёнка со своим родителем: обновление авторитета
   int cntMax = 1;

   for(int i = 0; i < popSize; i++)
     {
      success [i] = a [i].f > par [i].f;

      if(success [i])
         par [i].cnt++;
      else
         par [i].cnt = MathMax(1, par [i].cnt - 1);

      if(par [i].cnt > cntMax)
         cntMax = par [i].cnt;
     }

//--- правила и пул родители + дети
   for(int i = 0; i < popSize; i++)
     {
      //--- ребёнок: cnt = 1; при успехе наследует степени родителя без
      //--- изменений, при неудаче получает минимальные степени
      ArrayCopy(pool [popSize + i].c, a [i].c, 0, 0, coords);
      pool [popSize + i].f   = a [i].f;
      pool [popSize + i].cnt = 1;

      if(success [i])
        {
         pool [popSize + i].pw [0] = par [i].pw [0];
         pool [popSize + i].pw [1] = par [i].pw [1];
        }
      else
        {
         pool [popSize + i].pw [0] = powMin1;
         pool [popSize + i].pw [1] = powMin2;

         //--- родитель: степени пересчитываются по оставшемуся авторитету
         //--- в шкале [1; cntMax] текущей популяции; при cnt = 1 - минимум
         if(par [i].cnt == 1 || cntMax == 1)
           {
            par [i].pw [0] = powMin1;
            par [i].pw [1] = powMin2;
           }
         else
           {
            par [i].pw [0] = u.Scale(par [i].cnt, 1, cntMax, powMin1, powMax1);
            par [i].pw [1] = u.Scale(par [i].cnt, 1, cntMax, powMin2, powMax2);
           }
        }

      CopyAgent(pool [i], par [i]);
     }

//--- отбор: остаются popSize лучших
   u.Sorting(pool, poolT, popSize * 2);
   for(int i = 0; i < popSize; i++)
      CopyAgent(par [i], pool [i]);
  }
//+------------------------------------------------------------------+