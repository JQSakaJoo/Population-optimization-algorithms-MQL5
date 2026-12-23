//+------------------------------------------------------------------+
//|                                  Copyright 2007-2026, Andrey Dik |
//|                                https://www.mql5.com/ru/users/joo |
//+------------------------------------------------------------------+
#include "#C_AO.mqh"

//+------------------------------------------------------------------+
//| особь FOm: позиция + скорость                                    |
//+------------------------------------------------------------------+
struct S_FOm_Agent
  {
   double            c [];     // координаты
   double            v [];     // скорость
   double            f;        // приспособленность

   void              Init(int coords)
     {
      ArrayResize(c, coords);
      ArrayResize(v, coords);
      ArrayInitialize(c, 0.0);
      ArrayInitialize(v, 0.0);
      f = -DBL_MAX;
     }
  };
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| Fertilization Optimization M (модификация FO)                    |
//| H.N. Ghafil, S. Alsamia, K. Jarmai, Pollack Periodica 17 (2022)  |
//| doi 10.1556/606.2021.00343                                       |
//+------------------------------------------------------------------+
class C_AO_FOm : public C_AO
  {
public:
                    ~C_AO_FOm() {}
                     C_AO_FOm()
     {
      ao_name = "FOm";
      ao_desc = "Fertilization Optimization M";
      ao_link = "https://www.mql5.com/ru/articles/26567";

      popSize  = 10;      // размер популяции
      damping  = 0.98;    // коэффициент уменьшения x
      power    = 20.0;    // степень разброса: больше - ближе к центру
      moveProb = 0.2;     // вероятность изменения координаты

      ArrayResize(params, 4);
      params [0].name = "popSize";
      params [0].val = popSize;
      params [1].name = "damping";
      params [1].val = damping;
      params [2].name = "power";
      params [2].val = power;
      params [3].name = "moveProb";
      params [3].val = moveProb;
     }

   void               SetParams()
     {
      popSize  = (int)params [0].val;
      damping  = params [1].val;
      power    = params [2].val;
      moveProb = params [3].val;

      //--- нужны три разные особи: лучшая, средняя и худшая
      if(popSize < 3)
         popSize = 3;

      if(damping < 0.01)
         damping = 0.01;
      if(damping > 1.0)
         damping = 1.0;

      if(power < 0.01)
         power = 0.01;

      if(moveProb < 0.0)
         moveProb = 0.0;
      if(moveProb > 1.0)
         moveProb = 1.0;

      params [0].val = popSize;
      params [1].val = damping;
      params [2].val = power;
      params [3].val = moveProb;
     }

   bool               Init(const double &rangeMinP  [],
                           const double &rangeMaxP  [],
                           const double &rangeStepP [],
                           const int     epochsP = 0);

   void               Moving();
   void               Revision();

   //----------------------------------------------------------------
   double             damping;     // коэффициент уменьшения x
   double             power;       // степень разброса
   double             moveProb;    // вероятность изменения координаты

private:
   double             x;           // управляет затуханием скорости, общий для популяции
   int                mid;         // индекс средней особи

   S_FOm_Agent        p  [];       // [0; popSize-1] - родители, далее - потомки
   S_FOm_Agent        pT [];       // буфер сортировки
   double             K  [];       // среднее лучшей, средней и худшей особей
  };
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                              Init                                |
//+------------------------------------------------------------------+
bool C_AO_FOm::Init(const double &rangeMinP  [],
                    const double &rangeMaxP  [],
                    const double &rangeStepP [],
                    const int     epochsP = 0)
  {
   if(!StandardInit(rangeMinP, rangeMaxP, rangeStepP))
      return false;

   x   = 1.0;
   mid = (int)MathRound(popSize / 2.0) - 1;

   ArrayResize(K,  coords);
   ArrayResize(p,  popSize * 2);
   ArrayResize(pT, popSize * 2);

   for(int i = 0; i < popSize * 2; i++)
     {
      p  [i].Init(coords);
      pT [i].Init(coords);
     }

   return true;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                            Moving                                |
//+------------------------------------------------------------------+
void C_AO_FOm::Moving()
  {
//--- стартовая популяция: равномерно по всему пространству, скорость случайная:
//--- в пределах половины диапазона, без привязки к началу координат
   if(!revision)
     {
      for(int i = 0; i < popSize; i++)
         for(int c = 0; c < coords; c++)
           {
            a [i].c [c] = u.SeInDiSp(u.RNDfromCI(rangeMin [c], rangeMax [c]), rangeMin [c], rangeMax [c], rangeStep [c]);
            p [popSize + i].v [c] = u.RNDfromCI(-0.5, 0.5) * (rangeMax [c] - rangeMin [c]);
           }

      revision = true;
      return;
     }

//--- среднее лучшей, средней и худшей особей
   for(int c = 0; c < coords; c++)
      K [c] = (p [0].c [c] + p [mid].c [c] + p [popSize - 1].c [c]) / 3.0;

//--- множитель скорости; на длинных прогонах x уходит в ноль
   double decay = x > DBL_MIN ? MathExp(-1.0 / x) : 0.0;

//--- каждый родитель порождает одного потомка a[i]
   double pos;
   double vNew;
   int    must;

   for(int i = 0; i < popSize; i++)
     {
      must = u.RNDminusOne(coords);   // эта координата меняется всегда

      for(int c = 0; c < coords; c++)
        {
         pos  = p [i].c [c];
         vNew = decay * p [i].v [c];

         if(c == must || u.RNDprobab() < moveProb)
           {
            //--- центр разброса: сдвиг (cB - K) не зависит от начала координат
            pos = u.SeInDiSp(pos - vNew + cB [c] - K [c], rangeMin [c], rangeMax [c], 0.0);
            pos = u.PowerDistribution(pos, rangeMin [c], rangeMax [c], power);
           }

         a [i].c [c] = u.SeInDiSp(pos, rangeMin [c], rangeMax [c], rangeStep [c]);

         //--- затухшую скорость получает потомок, у родителя она прежняя
         p [popSize + i].v [c] = vNew;
        }
     }

   x *= damping;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                           Revision                               |
//+------------------------------------------------------------------+
void C_AO_FOm::Revision()
  {
//--- потомки дописываются за родителями (скорость уже записана в Moving)
   for(int i = 0; i < popSize; i++)
     {
      ArrayCopy(p [popSize + i].c, a [i].c, 0, 0, coords);
      p [popSize + i].f = a [i].f;
     }

//--- отбор: первые popSize особей становятся родителями; на первой эпохе
//--- места родителей заняты особями с f = -DBL_MAX, они уходят в хвост
   u.Sorting(p, pT, popSize * 2);

   if(p [0].f > fB)
     {
      fB = p [0].f;
      ArrayCopy(cB, p [0].c, 0, 0, coords);
     }
  }
//+------------------------------------------------------------------+