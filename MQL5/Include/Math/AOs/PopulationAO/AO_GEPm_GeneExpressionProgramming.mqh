//+------------------------------------------------------------------+
//|                                                        C_AO_GEPm |
//|                                  Copyright 2007-2026, Andrey Dik |
//|                                https://www.mql5.com/ru/users/joo |
//+------------------------------------------------------------------+
#include "#C_AO.mqh"

//+------------------------------------------------------------------+
//|GEPm — Gene Expression Programming, модификация для общей         |
//|оптимизации: геном GEP кодирует не значения координат, а правило  |
//|шага поиска. Особь = позиция + геном; потомок делает шаг по       |
//|формуле, которую выражает его геном, и занимает место родителя    |
//|(вместе с геномом), если он не хуже.                              |
//|                                                                  |
//|Структура генома и операторы — Ferreira (2001): head/tail, K-     |
//|выражение, мутация, IS, RIS, транспозиция гена, 1P/2P/генная      |
//|рекомбинация; Dc + массив констант гена (GEP-RNC). Гены связаны   |
//|сложением, как в мультигенных хромосомах автора.                  |
//|                                                                  |
//|Терминалы — нормированные разности, абсолютных координат нет:     |
//|   B = (cB_глоб - x) / w     направление на лучшего               |
//|   R = (x_r1 - x_r2) / w     разность двух случайных особей       |
//|   P = (x_r3 - x) / w        направление на случайного соседа     |
//|   ? = константа гена из [-1; 1]                                  |
//|Функции: + - *  (деление убрано: неограниченный шаг)              |
//|                                                                  |
//|Анти-чит по построению:                                           |
//| - шаг строится только из разностей — сдвиг системы координат не  |
//|   меняет траекторию, особой точки (центр, начало координат) нет; |
//| - одно правило применяется ко всем координатам, значения между   |
//|   координатами не переносятся;                                   |
//| - транспозиция гена при связке сложением не меняет шаг (как и    |
//|   пишет автор), т.е. безопасна.                                  |
//|                                                                  |
//|v1.1 [анти-чит]: слагаемые только из констант (+??, *?? ...)      |
//|давали одинаковый сдвиг c*w по всем координатам — дрейф вдоль     |
//|главной диагонали. Теперь из значения гена вычитается его         |
//|постоянная часть c0 = ET(0,0,0): шаг = ET(B,R,P) - ET(0,0,0).     |
//|Шаг равен нулю, когда все разности нулевые.                       |
//|Без константного дрейфа новый материал даёт только вентиль        |
//|moveProb (аналог CR в DE), по умолчанию 0.1.                      |
//+------------------------------------------------------------------+

//--- символы: терминалы 0..3, функции 4..6
#define GEPM_C      0     // '?' — константа
#define GEPM_B      1     // на лучшего
#define GEPM_R      2     // разность двух особей
#define GEPM_P      3     // на соседа
#define GEPM_NTERM  4
#define GEPM_ADD    4
#define GEPM_SUB    5
#define GEPM_MUL    6
#define GEPM_NSYM   7
#define GEPM_ELEM   3     // длины IS/RIS/Dc-элементов: 1, 2, 3

//+------------------------------------------------------------------+
struct S_GEPM_Gene
  {
   int               sym [];   // head + tail
   int               dc  [];   // Dc: индексы констант для '?'
   double            rnc [];   // константы гена

   void              Init(int hT, int t, int n)
     {
      ArrayResize(sym, hT);
      ArrayResize(dc,  t);
      ArrayResize(rnc, n);
     }
  };

//+------------------------------------------------------------------+
struct S_GEPM_Chrom
  {
   S_GEPM_Gene       g [];

   void              Init(int nGenes, int hT, int t, int n)
     {
      ArrayResize(g, nGenes);
      for(int i = 0; i < nGenes; i++)
         g [i].Init(hT, t, n);
     }
  };

//+------------------------------------------------------------------+
//| скомпилированный ген: узлы K-выражения с подставленными          |
//| константами, вычисляется для каждой координаты                   |
//+------------------------------------------------------------------+
struct S_GEPM_Node
  {
   int               sym;
   int               child;
   double            cval;
   double            val;
  };

struct S_GEPM_Prog
  {
   S_GEPM_Node       n [];
   int               len;
   double            c0;       // значение гена при B = R = P = 0 (постоянная часть)

   void              Init(int hT)
     {
      ArrayResize(n, hT);
      len = 0;
      c0  = 0.0;
     }
  };

//+------------------------------------------------------------------+
class C_AO_GEPm : public C_AO
  {
public:
                    ~C_AO_GEPm() {}
                     C_AO_GEPm()
     {
      ao_name = "GEPm";
      ao_desc = "Gene Expression Programming M";
      ao_link = "https://www.mql5.com/ru/articles/26417";

      popSize  = 30;   // особей = вычислений за эпоху
      headLen  = 10;   //≥0: длина головы гена h; хвост t = h + 1, Dc = t
      nGenes   = 3;    //≥1:число генов в правиле; их значения складываются
      nRnc     = 10;   //≥1: количество констант гена
      moveProb = 0.2;  //[0.0;1.0]: вероятность сдвига координаты (одна всегда)
      pMut     = 0.3;  //[0.0;1.0]: мутация, на позицию генома
      pIS      = 0.1;  //[0.0;1.0]: IS-транспозиция, на потомка
      pRIS     = 0.05; //[0.0;1.0]: RIS-транспозиция, на потомка
      pGT      = 0.05; //[0.0;1.0]: меняет раскладку генов для рекомбинаций
      p1P      = 0.3;  //[0.0;1.0]: одноточечная рекомбинация (обмен формулами)
      p2P      = 0.8;  //[0.0;1.0]: двухточечная рекомбинация (обмен формулами)
      pGR      = 0.1;  //[0.0;1.0]: перенос целого слагаемого правила
      pDcT     = 0.1;  //[0.0;1.0]: Dc-транспозиция
      pRnc     = 0.01; //[0.0;1.0]: мутация константы, на константу

      ArrayResize(params, 14);
      params [0].name  = "popSize";
      params [0].val   = popSize;
      params [1].name  = "headLen";
      params [1].val   = headLen;
      params [2].name  = "nGenes";
      params [2].val   = nGenes;
      params [3].name  = "nRnc";
      params [3].val   = nRnc;
      params [4].name  = "moveProb";
      params [4].val   = moveProb;
      params [5].name  = "pMut";
      params [5].val   = pMut;
      params [6].name  = "pIS";
      params [6].val   = pIS;
      params [7].name  = "pRIS";
      params [7].val   = pRIS;
      params [8].name  = "pGT";
      params [8].val   = pGT;
      params [9].name  = "p1P";
      params [9].val   = p1P;
      params [10].name = "p2P";
      params [10].val  = p2P;
      params [11].name = "pGR";
      params [11].val  = pGR;
      params [12].name = "pDcT";
      params [12].val  = pDcT;
      params [13].name = "pRnc";
      params [13].val  = pRnc;
     }

   void              SetParams()
     {
      popSize  = (int)params [0].val;
      headLen  = (int)params [1].val;
      nGenes   = (int)params [2].val;
      nRnc     = (int)params [3].val;
      moveProb = params [4].val;
      pMut     = params [5].val;
      pIS      = params [6].val;
      pRIS     = params [7].val;
      pGT      = params [8].val;
      p1P      = params [9].val;
      p2P      = params [10].val;
      pGR      = params [11].val;
      pDcT     = params [12].val;
      pRnc     = params [13].val;

      //--- агент + три разных соседа
      if(popSize < 4)
         popSize = 4;
      if(headLen < 0)
         headLen = 0;
      if(nGenes < 1)
         nGenes = 1;
      if(nRnc < 1)
         nRnc = 1;

      moveProb = Clip01(moveProb);
      pMut     = Clip01(pMut);
      pIS      = Clip01(pIS);
      pRIS     = Clip01(pRIS);
      pGT      = Clip01(pGT);
      p1P      = Clip01(p1P);
      p2P      = Clip01(p2P);
      pGR      = Clip01(pGR);
      pDcT     = Clip01(pDcT);
      pRnc     = Clip01(pRnc);

      params [0].val  = popSize;
      params [1].val  = headLen;
      params [2].val  = nGenes;
      params [3].val  = nRnc;
      params [4].val  = moveProb;
      params [5].val  = pMut;
      params [6].val  = pIS;
      params [7].val  = pRIS;
      params [8].val  = pGT;
      params [9].val  = p1P;
      params [10].val = p2P;
      params [11].val = pGR;
      params [12].val = pDcT;
      params [13].val = pRnc;
     }

   bool              Init(const double &rangeMinP  [],
                          const double &rangeMaxP  [],
                          const double &rangeStepP [],
                          const int     epochsP = 0);

   void              Moving();
   void              Revision();

   //----------------------------------------------------------------
   int               headLen;    //≥0: длина головы гена h; хвост t = h + 1, Dc = t
   int               nGenes;     //≥1:число генов в правиле; их значения складываются
   int               nRnc;       //≥1: количество констант гена
   double            moveProb;   //[0.0;1.0]: вероятность сдвига координаты (одна всегда)
   double            pMut;       //[0.0;1.0]: мутация, на позицию генома
   double            pIS;        //[0.0;1.0]: IS-транспозиция, на потомка
   double            pRIS;       //[0.0;1.0]: RIS-транспозиция, на потомка
   double            pGT;        //[0.0;1.0]: меняет раскладку генов для рекомбинаций
   double            p1P;        //[0.0;1.0]: одноточечная рекомбинация (обмен формулами)
   double            p2P;        //[0.0;1.0]: двухточечная рекомбинация (обмен формулами)
   double            pGR;        //[0.0;1.0]: перенос целого слагаемого правила
   double            pDcT;       //[0.0;1.0]: Dc-транспозиция
   double            pRnc;       //[0.0;1.0]: мутация константы, на константу
                                  
private:
   int               tailLen;   // t = h + 1
   int               hT;        // h + t
   int               geneLen;   // h + 2t
   int               total;     // nGenes * geneLen

   S_GEPM_Chrom      G    [];   // принятые геномы агентов
   S_GEPM_Chrom      K    [];   // геномы потомков текущей эпохи
   S_GEPM_Gene       tmpGene;
   S_GEPM_Prog       prog [];   // скомпилированные гены потомка

   double            Clip01(double v) { return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v); }
   int               RandInt(int n) { return n <= 1 ? 0 : MathRand() % n; }
   int               OtherThan(int i);

   void              CopyGene(S_GEPM_Gene &dst, const S_GEPM_Gene &src);
   void              CopyChrom(S_GEPM_Chrom &dst, const S_GEPM_Chrom &src);
   void              InsertSeq(int &arr [], int lim, const int &tr [], int L, int p);
   void              RandomGene(S_GEPM_Gene &Gn);

   void              Compile(const S_GEPM_Gene &Gn, S_GEPM_Prog &P);
   double            Eval(S_GEPM_Prog &P, double tb, double tr, double tp);

   void              Mutation(S_GEPM_Chrom &C);
   void              TranspIS(S_GEPM_Chrom &C);
   void              TranspRIS(S_GEPM_Chrom &C);
   void              GeneTransp(S_GEPM_Chrom &C);
   void              CopyRange(S_GEPM_Chrom &C, const S_GEPM_Chrom &D, int k1, int k2);
   void              OnePoint(S_GEPM_Chrom &C, const S_GEPM_Chrom &D);
   void              TwoPoint(S_GEPM_Chrom &C, const S_GEPM_Chrom &D);
   void              GeneRecomb(S_GEPM_Chrom &C, const S_GEPM_Chrom &D);
   void              TranspDc(S_GEPM_Chrom &C);
   void              RncMutation(S_GEPM_Chrom &C);
  };
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                              Init                                |
//+------------------------------------------------------------------+
bool C_AO_GEPm::Init(const double &rangeMinP  [],
                     const double &rangeMaxP  [],
                     const double &rangeStepP [],
                     const int     epochsP = 0)
  {
   if(!StandardInit(rangeMinP, rangeMaxP, rangeStepP))
      return false;

   tailLen = headLen + 1;
   hT      = headLen + tailLen;
   geneLen = hT + tailLen;
   total   = nGenes * geneLen;

   ArrayResize(G, popSize);
   ArrayResize(K, popSize);
   for(int i = 0; i < popSize; i++)
     {
      G [i].Init(nGenes, hT, tailLen, nRnc);
      K [i].Init(nGenes, hT, tailLen, nRnc);
     }

   tmpGene.Init(hT, tailLen, nRnc);

   ArrayResize(prog, nGenes);
   for(int g = 0; g < nGenes; g++)
      prog [g].Init(hT);

   return true;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| случайный индекс агента, не равный i                             |
//+------------------------------------------------------------------+
int C_AO_GEPm::OtherThan(int i)
  {
   int k = RandInt(popSize - 1);
   return k >= i ? k + 1 : k;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
void C_AO_GEPm::CopyGene(S_GEPM_Gene &dst, const S_GEPM_Gene &src)
  {
   ArrayCopy(dst.sym, src.sym, 0, 0, hT);
   ArrayCopy(dst.dc,  src.dc,  0, 0, tailLen);
   ArrayCopy(dst.rnc, src.rnc, 0, 0, nRnc);
  }

//+------------------------------------------------------------------+
//|                                                                  |
//+------------------------------------------------------------------+
void C_AO_GEPm::CopyChrom(S_GEPM_Chrom &dst, const S_GEPM_Chrom &src)
  {
   for(int g = 0; g < nGenes; g++)
      CopyGene(dst.g [g], src.g [g]);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| вставка tr[0..L-1] перед позицией p, конец обрезается по lim     |
//+------------------------------------------------------------------+
void C_AO_GEPm::InsertSeq(int &arr [], int lim, const int &tr [], int L, int p)
  {
   for(int k = lim - 1; k >= p + L; k--)
      arr [k] = arr [k - L];

   int e = p + L < lim ? p + L : lim;
   for(int k = p; k < e; k++)
      arr [k] = tr [k - p];
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| случайный ген: голова — любой символ, хвост — любой терминал     |
//+------------------------------------------------------------------+
void C_AO_GEPm::RandomGene(S_GEPM_Gene &Gn)
  {
   for(int k = 0; k < headLen; k++)
      Gn.sym [k] = RandInt(GEPM_NSYM);
   for(int k = headLen; k < hT; k++)
      Gn.sym [k] = RandInt(GEPM_NTERM);
   for(int k = 0; k < tailLen; k++)
      Gn.dc [k] = RandInt(nRnc);
   for(int k = 0; k < nRnc; k++)
      Gn.rnc [k] = u.RNDfromCI(-1.0, 1.0);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| ген -> узлы ORF: потомки функций, константы для '?' из Dc        |
//+------------------------------------------------------------------+
void C_AO_GEPm::Compile(const S_GEPM_Gene &Gn, S_GEPM_Prog &P)
  {
   int need = 1;
   int len  = 0;
   while(need > 0)
     {
      need += (Gn.sym [len] < GEPM_NTERM) ? -1 : 1;
      len++;
     }
   P.len = len;

   int ptr = 1;
   int q   = 0;
   for(int j = 0; j < len; j++)
     {
      P.n [j].sym = Gn.sym [j];
      if(Gn.sym [j] >= GEPM_NTERM)
        {
         P.n [j].child = ptr;
         ptr += 2;
        }
      else
         if(Gn.sym [j] == GEPM_C)
           {
            P.n [j].cval = Gn.rnc [Gn.dc [q]];
            q++;
           }
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| значение гена для одной координаты                               |
//+------------------------------------------------------------------+
double C_AO_GEPm::Eval(S_GEPM_Prog &P, double tb, double tr, double tp)
  {
   double x, y;
   for(int j = P.len - 1; j >= 0; j--)
     {
      switch(P.n [j].sym)
        {
         case GEPM_C:
            P.n [j].val = P.n [j].cval;
            break;
         case GEPM_B:
            P.n [j].val = tb;
            break;
         case GEPM_R:
            P.n [j].val = tr;
            break;
         case GEPM_P:
            P.n [j].val = tp;
            break;
         default:
            x = P.n [P.n [j].child].val;
            y = P.n [P.n [j].child + 1].val;
            if(P.n [j].sym == GEPM_ADD)
               P.n [j].val = x + y;
            else
               if(P.n [j].sym == GEPM_SUB)
                  P.n [j].val = x - y;
               else
                  P.n [j].val = x * y;
            break;
        }
     }
   return P.n [0].val;
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| мутация на позицию: голова — любой символ, хвост — терминал,     |
//| Dc — индекс константы                                            |
//+------------------------------------------------------------------+
void C_AO_GEPm::Mutation(S_GEPM_Chrom &C)
  {
   for(int g = 0; g < nGenes; g++)
     {
      for(int k = 0; k < headLen; k++)
         if(u.RNDprobab() < pMut)
            C.g [g].sym [k] = RandInt(GEPM_NSYM);

      for(int k = headLen; k < hT; k++)
         if(u.RNDprobab() < pMut)
            C.g [g].sym [k] = RandInt(GEPM_NTERM);

      for(int k = 0; k < tailLen; k++)
         if(u.RNDprobab() < pMut)
            C.g [g].dc [k] = RandInt(nRnc);
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| IS: копия отрезка head+tail любого гена -> голова любого гена,   |
//| кроме корня                                                      |
//+------------------------------------------------------------------+
void C_AO_GEPm::TranspIS(S_GEPM_Chrom &C)
  {
   if(headLen < 2)
      return;

   int L = 1 + RandInt(GEPM_ELEM);
   if(L > headLen - 1)
      L = headLen - 1;

   int gs = RandInt(nGenes);
   int s  = RandInt(hT - L + 1);

   int tr [GEPM_ELEM];
   for(int k = 0; k < L; k++)
      tr [k] = C.g [gs].sym [s + k];

   int gt = RandInt(nGenes);
   int p  = 1 + RandInt(headLen - 1);
   InsertSeq(C.g [gt].sym, headLen, tr, L, p);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| RIS: отрезок от первой функции после случайной точки головы      |
//| копируется в корень того же гена                                 |
//+------------------------------------------------------------------+
void C_AO_GEPm::TranspRIS(S_GEPM_Chrom &C)
  {
   if(headLen < 1)
      return;

   int g = RandInt(nGenes);
   int j = RandInt(headLen);
   while(j < headLen && C.g [g].sym [j] < GEPM_NTERM)
      j++;
   if(j >= headLen)
      return;

   int L = 1 + RandInt(GEPM_ELEM);
   if(L > headLen)
      L = headLen;

   int tr [GEPM_ELEM];
   for(int k = 0; k < L; k++)
      tr [k] = C.g [g].sym [j + k];

   InsertSeq(C.g [g].sym, headLen, tr, L, 0);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| транспозиция гена: ген (кроме первого) уходит в начало;          |
//| при связке сложением шаг не меняется                             |
//+------------------------------------------------------------------+
void C_AO_GEPm::GeneTransp(S_GEPM_Chrom &C)
  {
   if(nGenes < 2)
      return;

   int g = 1 + RandInt(nGenes - 1);

   CopyGene(tmpGene, C.g [g]);
   for(int k = g; k > 0; k--)
      CopyGene(C.g [k], C.g [k - 1]);
   CopyGene(C.g [0], tmpGene);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| позиции [k1; k2) склейки генов донора D переходят в C; ген,      |
//| попавший целиком, копируется с константами               [адапт.]|
//| у автора потомков двое, здесь сохраняется один — потомок агента  |
//+------------------------------------------------------------------+
void C_AO_GEPm::CopyRange(S_GEPM_Chrom &C, const S_GEPM_Chrom &D, int k1, int k2)
  {
   int g1 = k1 / geneLen;
   int g2 = (k2 - 1) / geneLen;
   int gs, from, to;

   for(int g = g1; g <= g2; g++)
     {
      gs   = g * geneLen;
      from = (k1 > gs ? k1 : gs) - gs;
      to   = (k2 < gs + geneLen ? k2 : gs + geneLen) - gs;

      if(from == 0 && to == geneLen)
         CopyGene(C.g [g], D.g [g]);
      else
         for(int k = from; k < to; k++)
           {
            if(k < hT)
               C.g [g].sym [k] = D.g [g].sym [k];
            else
               C.g [g].dc [k - hT] = D.g [g].dc [k - hT];
           }
     }
  }

//+------------------------------------------------------------------+
//|                                                                  |
//+------------------------------------------------------------------+
void C_AO_GEPm::OnePoint(S_GEPM_Chrom &C, const S_GEPM_Chrom &D)
  {
   if(total < 2)
      return;
   CopyRange(C, D, 1 + RandInt(total - 1), total);
  }

//+------------------------------------------------------------------+
//|                                                                  |
//+------------------------------------------------------------------+
void C_AO_GEPm::TwoPoint(S_GEPM_Chrom &C, const S_GEPM_Chrom &D)
  {
   if(total < 3)
      return;

   int k1 = 1 + RandInt(total - 1);
   int k2 = 1 + RandInt(total - 2);
   if(k2 >= k1)
      k2++;
   if(k1 > k2)
     {
      int t = k1;
      k1 = k2;
      k2 = t;
     }
   CopyRange(C, D, k1, k2);
  }

//+------------------------------------------------------------------+
//|                                                                  |
//+------------------------------------------------------------------+
void C_AO_GEPm::GeneRecomb(S_GEPM_Chrom &C, const S_GEPM_Chrom &D)
  {
   int g = RandInt(nGenes);
   CopyGene(C.g [g], D.g [g]);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//| Dc-транспозиция по схеме IS внутри Dc одного гена        [адапт.]|
//+------------------------------------------------------------------+
void C_AO_GEPm::TranspDc(S_GEPM_Chrom &C)
  {
   int g = RandInt(nGenes);

   int L = 1 + RandInt(GEPM_ELEM);
   if(L > tailLen)
      L = tailLen;

   int s = RandInt(tailLen - L + 1);

   int tr [GEPM_ELEM];
   for(int k = 0; k < L; k++)
      tr [k] = C.g [g].dc [s + k];

   InsertSeq(C.g [g].dc, tailLen, tr, L, RandInt(tailLen));
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
void C_AO_GEPm::RncMutation(S_GEPM_Chrom &C)
  {
   for(int g = 0; g < nGenes; g++)
      for(int k = 0; k < nRnc; k++)
         if(u.RNDprobab() < pRnc)
            C.g [g].rnc [k] = u.RNDfromCI(-1.0, 1.0);
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                            Moving                                |
//+------------------------------------------------------------------+
void C_AO_GEPm::Moving()
  {
//--- стартовая популяция: случайные позиции и случайные геномы;
//--- геномы кладутся в K и принимаются в Revision по общему правилу
   if(!revision)
     {
      for(int i = 0; i < popSize; i++)
        {
         for(int c = 0; c < coords; c++)
            a [i].c [c] = u.SeInDiSp(u.RNDfromCI(rangeMin [c], rangeMax [c]), rangeMin [c], rangeMax [c], rangeStep [c]);

         for(int g = 0; g < nGenes; g++)
            RandomGene(K [i].g [g]);
        }
      revision = true;
      return;
     }

   int    d, d2, r1, r2, r3, j0;
   double x, w, s;

   for(int i = 0; i < popSize; i++)
     {
      //--- геном потомка: копия генома агента + операторы GEP
      CopyChrom(K [i], G [i]);

      //--- донор для рекомбинаций: турнир из двух (автор: при элитизме
      //--- схема отбора не важна)                                 [адапт.]
      d  = OtherThan(i);
      d2 = OtherThan(i);
      if(a [d2].fB > a [d].fB)
         d = d2;

      //--- порядок операторов — рис. 1 (Ferreira 2001), Dc-операторы в конце
      Mutation(K [i]);
      if(u.RNDprobab() < pIS)
         TranspIS(K [i]);
      if(u.RNDprobab() < pRIS)
         TranspRIS(K [i]);
      if(u.RNDprobab() < pGT)
         GeneTransp(K [i]);
      if(u.RNDprobab() < p1P)
         OnePoint(K [i], G [d]);
      if(u.RNDprobab() < p2P)
         TwoPoint(K [i], G [d]);
      if(u.RNDprobab() < pGR)
         GeneRecomb(K [i], G [d]);
      if(u.RNDprobab() < pDcT)
         TranspDc(K [i]);
      RncMutation(K [i]);

      //--- выражение генома -> правило шага; постоянная часть гена
      //--- вычитается, чтобы не было сдвига вдоль диагонали     [анти-чит]
      for(int g = 0; g < nGenes; g++)
        {
         Compile(K [i].g [g], prog [g]);
         prog [g].c0 = Eval(prog [g], 0.0, 0.0, 0.0);
        }

      //--- три разных соседа, не равных i
      r1 = OtherThan(i);
      do
         r2 = OtherThan(i);
      while(r2 == r1);
      do
         r3 = OtherThan(i);
      while(r3 == r1 || r3 == r2);

      j0 = RandInt(coords);

      for(int c = 0; c < coords; c++)
        {
         x = a [i].cB [c];

         if(c != j0 && u.RNDprobab() >= moveProb)
           {
            a [i].c [c] = x;
            continue;
           }

         w = rangeMax [c] - rangeMin [c];
         if(w <= 0.0)
           {
            a [i].c [c] = x;
            continue;
           }

         s = 0.0;
         for(int g = 0; g < nGenes; g++)
            s += Eval(prog [g],
                      (cB [c] - x) / w,
                      (a [r1].cB [c] - a [r2].cB [c]) / w,
                      (a [r3].cB [c] - x) / w) - prog [g].c0;

         a [i].c [c] = u.SeInDiSp(x + s * w, rangeMin [c], rangeMax [c], rangeStep [c]);
        }
     }
  }
//+------------------------------------------------------------------+

//+------------------------------------------------------------------+
//|                           Revision                               |
//| потомок не хуже — занимает место агента вместе со своим геномом; |
//| равенство допускает нейтральный дрейф генома                     |
//+------------------------------------------------------------------+
void C_AO_GEPm::Revision()
  {
   for(int i = 0; i < popSize; i++)
     {
      if(a [i].f >= a [i].fB)
        {
         a [i].fB = a [i].f;
         ArrayCopy(a [i].cB, a [i].c, 0, 0, coords);
         CopyChrom(G [i], K [i]);
        }

      if(a [i].f > fB)
        {
         fB = a [i].f;
         ArrayCopy(cB, a [i].c, 0, 0, coords);
        }
     }
  }
//+------------------------------------------------------------------+