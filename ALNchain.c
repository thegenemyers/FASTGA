/*********************************************************************************
 * MIT License                                                                   *
 *                                                                               *
 * Copyright (c) 2024 Chenxi Zhou <chnx.zhou@gmail.com>                          *
 *                                                                               *
 * Permission is hereby granted, free of charge, to any person obtaining a copy  *
 * of this software and associated documentation files (the "Software"), to deal *
 * in the Software without restriction, including without limitation the rights  *
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell     *
 * copies of the Software, and to permit persons to whom the Software is         *
 * furnished to do so, subject to the following conditions:                      *
 *                                                                               *
 * The above copyright notice and this permission notice shall be included in    *
 * all copies or substantial portions of the Software.                           *
 *                                                                               *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR    *
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,      *
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE   *
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER        *
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, *
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE *
 * SOFTWARE.                                                                     *
 *********************************************************************************/

/********************************** Revision History *****************************
 *                                                                               *
 * 22/05/24 - Chenxi Zhou: Created                                               *
 *                                                                               *
 *********************************************************************************/

#define VERSION "0.1"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>
#include <unistd.h>
#include <limits.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>

#include "GDB.h"
#include "hash.h"
#include "align.h"
#include "alncode.h"

static char *Usage[] = 
  { "[-vGn] [-g<int(10000)[,<float(0.1)>]>] [-p<float(0.1)>] [-z<float(0.1)>]",
    "[-c<float(0.3)>] [-m<int(10000)>] [-f<float(0.05)>] [-C<float(0.3)>]", 
    "[-M<int(50000)>] [-D<float(2.0)>] [-E<float(0.9)>] [-R<ref:path>] [-Q<qry:path>]",
    "[-S:<sort:path>] [-a<float(0.2)>] [-x<float(0.5)>] [-s<float(0.5)>]",
    "[-T<int(8)>] [-o<output:path>[.1aln]] <alignments:path>[.1aln]"
  };

#undef DEBUG_CHAIN

static int VERBOSE; // -v

  //  Genome skeletons and auxiliary info

static int ISTWO;                           // If two GDBs are different

static GDB           _AGDB, *AGDB = &_AGDB;  //  1st genome skeleton with parts ...
static GDB           _BGDB, *BGDB = &_BGDB;  //  2nd genome skeleton with parts ...

static int           NASCAFF;     // Number scaffolds
static int           NACONTIG;    // Number contigs
static GDB_SCAFFOLD *ASCAFFS;     // Scaffold record array
static GDB_CONTIG   *ACONTIG;     // Contig record array
static char         *AHEADER;     // Scaffold name buffer

static int           NBSCAFF;     // Number scaffolds
static int           NBCONTIG;    // Number contigs
static GDB_SCAFFOLD *BSCAFFS;     // Scaffold record array
static GDB_CONTIG   *BCONTIG;     // Contig record array
static char         *BHEADER;     // Scaffold name buffer

static size_t fieldSize[128];

static int NTHREADS = 8;

typedef struct ALIGN 
  { uint32 aread:31, top:1;
    uint32 bread:31, rev:1;
    int64 abpos, aepos;
    int64 bbpos, bepos;
    int64  mlen;
    uint32 which;
    double sdiff;
    double score;
    struct ALIGN *next;
  } ALIGN;

static ALIGN *ALIGNS = NULL;
static int64  NALIGN = 0;

// tree node for chaining
#define HEAD 1
#define LINK 2

typedef struct AlnNode 
  { struct AlnNode *L, *R;
    struct AlnNode *next;
    int64 abpos, aepos;
    int64 bbpos, bepos;
    int64  alen;
    int64  smax;      // largest alen in the subtree rooted here (KD-tree)
    uint32 clen:30, type:2;
    uint32 which;
    double score;
  } AlnNode;

typedef struct
 { int64 beg;
   int64 end;
 } RANGE;

typedef struct
  { uint32 which;
    double event;
  } DBLOrder;

typedef struct
  { uint32 which;
    uint64 event;
  } U64Order;

typedef struct
  { uint64 index;
    uint32 aread:31, top:1;
    uint32 bread:31, rev:1;
    int64  size, span, mlen;
    uint32 narng, nbrng;
    RANGE *arngs, *brngs;
    double mpos;
  } ScafPair;

#define ROUNDUP32(x) (--(x), (x)|=(x)>>1, (x)|=(x)>>2, (x)|=(x)>>4, (x)|=(x)>>8, (x)|=(x)>>16, ++(x))
#define ARRAY(type) struct { size_t n, m; type *a; }
#define ARRAY_INIT(v) ((v)->n = (v)->m = 0, (v)->a = 0)
#define ARRAY_FREE(v) (free((v)->a), ARRAY_INIT(v))
#define ARRAY_CLEAR(v) ((v)->n = 0)

#define ARRAY_PUSH(type, v, x) do                                       \
  { if ((v)->n == (v)->m)                                               \
      { (v)->m = (v)->m? (v)->m<<1 : 1024;                              \
        (v)->a = (type *) Realloc((v)->a, sizeof(type) * (v)->m, NULL); \
      }                                                                 \
    (v)->a[(v)->n++] = (x);                                             \
  } while (0)

#define ARRAY_PUSHP(type, v, p) do                                      \
  { if ((v)->n == (v)->m)                                               \
      { (v)->m = (v)->m? (v)->m<<1 : 1024;                              \
        (v)->a = (type *) Realloc((v)->a, sizeof(type) * (v)->m, NULL); \
      }                                                                 \
    *(p) = &(v)->a[(v)->n++];                                           \
  } while (0)

#define ARRAY_RESIZE(type, v, s) do                                     \
  { if ((v)->m < (s))                                                   \
      { (v)->m = (s);                                                   \
        ROUNDUP32((v)->m);                                              \
        (v)->a = (type *) Realloc((v)->a, sizeof(type) * (v)->m, NULL); \
      }                                                                 \
  } while (0)

static int dblDescOrder(const void *a, const void *b)
{ double x, y;
  x = ((DBLOrder *) a)->event;
  y = ((DBLOrder *) b)->event;
  if (x != y)
    return ((x < y) - (x > y));
  return ((((DBLOrder *) a)->which > ((DBLOrder *) b)->which) -
          (((DBLOrder *) a)->which < ((DBLOrder *) b)->which));
}

/***
static int dblAsecOrder(const void *a, const void *b)
{ double x, y;
  x = ((DBLOrder *) a)->event;
  y = ((DBLOrder *) b)->event;
  return ((x > y) - (x < y));
}

static int u64DescOrder(const void *a, const void *b)
{ uint64 x, y;
  x = ((U64Order *) a)->event;
  y = ((U64Order *) b)->event;
  return ((x < y) - (x > y));
}

static int u64AsecOrder(const void *a, const void *b)
{ uint64 x, y;
  x = ((U64Order *) a)->event;
  y = ((U64Order *) b)->event;
  return ((x > y) - (x < y));
}
**/

int64 rangeSetSize(RANGE *ranges, int n)
{ int i;
  int64 c;
  c = 0;
  for (i = 0; i < n; i++)
    c += ranges[i].end - ranges[i].beg;
  return (c);
}

#define UNSORTED 0
#define SORTED   1

static int rangeOrder(const void *l, const void *r)
{ RANGE *x = (RANGE *) l;
  RANGE *y = (RANGE *) r;
  int64 xm, ym;

  xm = x->beg;
  ym = y->beg;
  if (xm == ym)
    { xm = x->end;
      ym = y->end;
    }
  return ((xm > ym) - (xm < ym));
}

static inline int mergeRanges(RANGE *ranges, int n, int sorted)
{ if (n <= 0) return (0);
  
  if (!sorted)
    qsort(ranges, n, sizeof(RANGE), rangeOrder);

  int i, r;
  r = 0;
  for (i = 1; i < n; i++)
    { if (ranges[i].beg <= ranges[r].end) 
        { if (ranges[i].end > ranges[r].end)
            ranges[r].end = ranges[i].end;
        }
      else ranges[++r] = ranges[i];
    }
  return (r + 1);
}

static int mergeRangeFuzzy(RANGE *ranges, int n, int fz, int sorted)
{ if (n <= 0) return (0);

  if (!sorted)
    qsort(ranges, n, sizeof(RANGE), rangeOrder);

  int i, r;
  r = 0;
  for (i = 1; i < n; i++)
    { if (ranges[i].beg <= ranges[r].end + fz)
        { if (ranges[i].end > ranges[r].end)
            ranges[r].end = ranges[i].end;
        }
      else ranges[++r] = ranges[i];
    }
  return (r + 1);
}

static void mergeSorted(RANGE *aranges, int na, RANGE *branges, int nb)
{ if (nb <= 0) return;

  int i, j, k;

  i = na - 1;
  j = nb - 1;
  k = na + nb - 1;
  while (i >= 0 && j >= 0)
    { if (rangeOrder(aranges+i, branges+j) > 0)
        aranges[k--] = aranges[i--];
      else
        aranges[k--] = branges[j--];
    }

  while (j >= 0)
    aranges[k--] = branges[j--];
}

static int64 sortedRangeOverlap(RANGE *ranges, int n)
{ int i;
  int64 ovl, end;
  ovl = 0;
  end = ranges[0].end;
  for (i = 1; i < n; i++)
    { if (ranges[i].beg <= end)
        { if (ranges[i].end > end)
            { ovl += end - ranges[i].beg;
              end  = ranges[i].end;
            }
          else
            ovl += ranges[i].end - ranges[i].beg;
        }
      else end = ranges[i].end;
    }
  
  return (ovl); 
}

int sortedRange(RANGE *ranges, int n)
{ if (n <= 0) return (1);
  int i;
  for (i = 1; i < n; i++)
    if (rangeOrder(ranges+i-1, ranges+i) > 0)
      return (0);
  return (1);
}

int mergeSortedRangeFuzzy(RANGE *aranges, int na, RANGE *branges, int nb, int fz, int64 *len)
{ mergeSorted(aranges, na, branges, nb);

  if (len) *len = sortedRangeOverlap(aranges, na + nb);
  
  return (mergeRangeFuzzy(aranges, na + nb, fz, SORTED));
}

static inline int64 BPOSX(AlnNode *node)
{ return (node->abpos); }

static inline int64 BPOSY(AlnNode *node)
{ return (node->bbpos); }

static inline int64 EPOSX(AlnNode *node)
{ return (node->aepos); }

static inline int64 EPOSY(AlnNode *node)
{ return (node->bepos); }

static int64 (*BPFUNCS[2])(AlnNode *) = { BPOSX, BPOSY };

static int64 (*EPFUNCS[2])(AlnNode *) = { EPOSX, EPOSY };

static inline void swap(int *a, int *b)
{ int t = *a; *a = *b; *b = t; }

// insertion sort for smaller arrays
static int partition5(AlnNode *nodes, int *order, int low, int high, 
  int64 (*position)(AlnNode *))
{ int i, j, k;
  int64 p;
  for (i = low + 1; i <= high; i++)
    { k = order[i];
      p = position(nodes + k);
      j = i - 1;
      while (j >= low && position(nodes + order[j]) > p)
        { order[j + 1] = order[j];
          j--;
        }
      order[j + 1] = k;
    }
  return ((low + high) / 2);
}

// three-way partition around the value at k: on return order[low..*lt-1] < p,
// order[*lt..*gt] == p and order[*gt+1..high] > p. Grouping the keys equal to the
// pivot keeps quickSelect linear when many nodes share a position; a two-way
// partition peels off one equal key per round, and with the median-of-medians
// recursion that becomes super-polynomial (a long run of equal end positions)
static void partition(AlnNode *nodes, int *order, int low, int high, int k,
  int64 (*position)(AlnNode *), int *lt, int *gt)
{ int i, l, g;
  int64 p, v;
  p = position(nodes + order[k]);
  l = low;
  g = high;
  i = low;
  while (i <= g)
    { v = position(nodes + order[i]);
      if (v < p)
        swap(order+(l++), order+(i++));
      else if (v > p)
        swap(order+i, order+(g--));
      else
        i++;
    }
  *lt = l;
  *gt = g;
}

static int quickSelect(AlnNode *nodes, int *order, int low, int high, int k, 
  int64 (*position)(AlnNode *));

#define USE_MEDIAN_MEDIAN

// median of medians
// to guarantee O(n) worst-case
static int selectPivot(AlnNode *nodes, int *order, int low, int high, 
  int64 (*position)(AlnNode *))
{
#ifndef USE_MEDIAN_MEDIAN
  // it seems even better than using median of medians?
  // may be a good empirical guess since X-Y correlate?
  return ((low + high) / 2);
#endif
  
  if (high - low < 5)
    return (partition5(nodes, order, low, high, position));
  
  int i, n, m, l, h;
  n = (high - low + 5) / 5;
  for (i = 0, l = low; l <= high; i++, l += 5)
    { h = l + 4;
      if (h > high)
        h = high;
      m = partition5(nodes, order, l, h, position);
      swap(order+low+i, order+m);
    }

  return (quickSelect(nodes, order, low, low + n - 1, low + n / 2, position));
}

// partition by median
static int quickSelect(AlnNode *nodes, int *order, int low, int high, int k, 
  int64 (*position)(AlnNode *))
{ int i, lt, gt;
  i = selectPivot(nodes, order, low, high, position);
  partition(nodes, order, low, high, i, position, &lt, &gt);
  if (k < lt)
    return (quickSelect(nodes, order, low, lt - 1, k, position));
  else if (k > gt)
    return (quickSelect(nodes, order, gt + 1, high, k, position));
  else
    return (k);
}

static AlnNode *buildKDTree(AlnNode *nodes, int *order, int low, int high, int depth)
{ if (low > high) return (NULL);
  
  int i;
  AlnNode *root;

  i = (low + high) >> 1;
  quickSelect(nodes, order, low, high, i, EPFUNCS[depth & 1]);

  root = nodes + order[i];
  root->L = buildKDTree(nodes, order, low, i - 1, depth + 1);
  root->R = buildKDTree(nodes, order, i + 1, high, depth + 1);
  root->smax = root->alen;
  if (root->L != NULL && root->L->smax > root->smax)
    root->smax = root->L->smax;
  if (root->R != NULL && root->R->smax > root->smax)
    root->smax = root->R->smax;
 
  return (root);
}

static void buildKDTreeChain(AlnNode *root, AlnNode *query, int maxGapSize, 
  double maxGapFrac, double gapPenalty, int depth)
{ if (root == NULL || query == NULL) return;

  int axis;
  int64 rpos, qpos, maxGap, gap[2], ovl[2], ext[2];
  int64 alen;
  double score;

  axis = depth & 1;
  
  alen = root->alen;
  if (query->alen > alen) alen = query->alen;
  maxGap = (int64) ((double) alen * maxGapFrac + .499);
  if (maxGap < maxGapSize) maxGap = maxGapSize;
  
  gap[0] = BPOSX(query) - EPOSX(root);
  gap[1] = BPOSY(query) - EPOSY(root);
  ovl[0] = ovl[1] = 0;
  if (gap[0] < 0) {
      ovl[0] = -gap[0];
      gap[0] = 0;
  }
  if (gap[1] < 0) {
      ovl[1] = -gap[1];
      gap[1] = 0;
  }
  ext[0] = EPOSX(query) - (gap[0]>0?BPOSX(query):EPOSX(root));
  ext[1] = EPOSY(query) - (gap[1]>0?BPOSY(query):EPOSY(root));

  if (root->type && root != query &&
      ext[0] > 0 && ext[1] > 0 &&
      gap[0] <= maxGap && gap[1] <= maxGap && 
      ovl[0] <= maxGap && ovl[1] <= maxGap) {
      score = root->score + query->alen
          - (gap[0] + gap[1] + ovl[0] + ovl[1]) * gapPenalty;
      //  equal scores: prefer the predecessor with the smaller index, so the result
      //    does not depend on the order in which the KD-tree is searched
      if (score > query->score ||
          (score == query->score && query->next != NULL && root->which < query->next->which)) {
          query->next  = root;
          query->clen  = root->clen + 1;
          query->score = score;
      }
  }

  //  prune each subtree with the largest gap any of its nodes could allow:
  //    the limit depends on max(node alen, query alen), so use the subtree's largest alen
  rpos = EPFUNCS[axis](root);
  qpos = BPFUNCS[axis](query);
  if (root->L != NULL)
    { alen = root->L->smax;
      if (query->alen > alen) alen = query->alen;
      maxGap = (int64) ((double) alen * maxGapFrac + .499);
      if (maxGap < maxGapSize) maxGap = maxGapSize;
      if (qpos - maxGap <= rpos)
        buildKDTreeChain(root->L, query, maxGapSize, maxGapFrac, gapPenalty, depth + 1);
    }
  if (root->R != NULL)
    { alen = root->R->smax;
      if (query->alen > alen) alen = query->alen;
      maxGap = (int64) ((double) alen * maxGapFrac + .499);
      if (maxGap < maxGapSize) maxGap = maxGapSize;
      if (qpos + maxGap >= rpos)
        buildKDTreeChain(root->R, query, maxGapSize, maxGapFrac, gapPenalty, depth + 1);
    }
}

static void backtrackChain(AlnNode *node, double maxZDrop, double gapPenalty)
{ if (node->type) return;
  
  double minScore, zScore, score;
  int clen;
  int64 gap[2], ovl[2];
  uint32 which;
  AlnNode *head, *next;

  maxZDrop += 1.;

  minScore = node->score;
  zScore = minScore * maxZDrop;
  which = node->which; // best position to break
  next = node->next;
  while (next)
    { if (next->type || next->score > zScore)
        // reach the end of chain
        // or reach z-drop limit
        break;
      if (next->score < minScore) 
        { minScore = next->score;
          zScore = minScore * maxZDrop;
          which = next->which;
        }
      next = next->next;
    }

  // make chain and calculate score
  head = node;
  head->type = HEAD;
  score = node->alen;
  next = node->next;
  clen = 1;
  while (next) 
    { if (next->type || node->which == which) 
        { node->next = NULL;
          break;
        }
      gap[0] = BPOSX(node) - EPOSX(next);
      gap[1] = BPOSY(node) - EPOSY(next);
      ovl[0] = ovl[1] = 0;
      if (gap[0] < 0) 
        { ovl[0] = -gap[0];
          gap[0] = 0;
        }
      if (gap[1] < 0)
        { ovl[1] = -gap[1];
          gap[1] = 0;
        }
      score += next->alen - (gap[0] + gap[1] + ovl[0] + ovl[1]) * gapPenalty;
      
      node = next;
      node->type = LINK;
      clen++;

      next = node->next;
    }
  
  head->score = score;
  head->clen  = clen;
}

static void popKDtreeChain(AlnNode *nodes, int acnt, DBLOrder *order, 
  double maxZDrop, double gapPenalty)
{ int i;
  for (i = 0; i < acnt; i++) 
    { order[i].which = i;
      order[i].event = nodes[i].score;
      nodes[i].type = 0;
    }
  
  qsort(order, acnt, sizeof(DBLOrder), dblDescOrder); 

  for (i = 0; i < acnt; i++)
    backtrackChain(nodes + order[i].which, maxZDrop, gapPenalty);
}

static inline void collectChainRanges(ALIGN *aln, int64 slen, RANGE *arngs, RANGE *brngs, 
  int revb, int *_na, int *_nb)
{
    int n, na, nb;
    n = 0;
    while (aln) 
      { arngs[n] = (RANGE) {aln->abpos, aln->aepos};
        if (aln->rev && revb)
          brngs[n] = (RANGE) {slen - aln->bepos, slen - aln->bbpos};
        else
          brngs[n] = (RANGE) {aln->bbpos, aln->bepos};
        n++;
        aln = aln->next;
      }
    na = mergeRanges(arngs, n, 0);
    nb = mergeRanges(brngs, n, 0);

    if (_na) *_na = na;
    if (_nb) *_nb = nb;
}

static inline void makeAlnNode(ALIGN *aln, int64 slen, uint32 which, RANGE *arngs, RANGE *brngs, AlnNode *node)
{ int na, nb;

  na = nb = 0;
  collectChainRanges(aln, slen, arngs, brngs, 1, &na, &nb);

  memset(node, 0, sizeof(AlnNode));
  node->abpos = arngs[0].beg;
  node->aepos = arngs[na-1].end;
  node->bbpos = brngs[0].beg;
  node->bepos = brngs[nb-1].end;
  node->alen = rangeSetSize(arngs, na) + rangeSetSize(brngs, nb);
  node->score = node->alen;
  node->which = which;
}

static inline double alnSize(ALIGN *aln)
{ return ((aln->aepos - aln->abpos) + (aln->bepos - aln->bbpos)); }


static void filterChain(ALIGN *alns, int acnt, double maxOverlap, int minGapFill,
  DBLOrder *order, RANGE *xranges, RANGE *yranges, RANGE *xrange1, RANGE *yrange1)
{ int i, nchain, nseg, xmseg, ymseg, xnseg, ynseg;
  int64 xlen, xcov, ylen, ycov;
  RANGE *range;
  ALIGN *aln;

  nchain = 0;
  for (i = 0; i < acnt; i++)
    if (alns[i].top)
      nchain++;
  
  if (nchain == 0)
    return;
  
  nchain = 0;
  for (i = 0; i < acnt; i++)
    { if (alns[i].top)
        { order[nchain].event = alns[i].score;
          order[nchain].which = i;
          nchain++;
        }
    }

  qsort(order, nchain, sizeof(DBLOrder), dblDescOrder);
  
  // primary chain
  aln = alns + order[0].which;
  nseg = 0;
  while (aln)
    { range = xranges + nseg;
      range->beg = aln->abpos;
      range->end = aln->aepos;
      range = yranges + nseg;
      range->beg = aln->bbpos;
      range->end = aln->bepos;
      nseg++;
      aln = aln->next;
    }
  xmseg = mergeRangeFuzzy(xranges, nseg, minGapFill, UNSORTED);
  ymseg = mergeRangeFuzzy(yranges, nseg, minGapFill, UNSORTED);

  for (i = 1; i < nchain; i++)
    { xcov = ycov = 0;

      aln = alns + order[i].which;
      nseg = 0;
      while (aln)
        { range = xrange1 + nseg;
          range->beg = aln->abpos;
          range->end = aln->aepos;
          nseg++;
          aln = aln->next;
        }

      nseg  = mergeRangeFuzzy(xrange1, nseg, 0, UNSORTED);
      xlen  = rangeSetSize(xrange1, nseg);
      xnseg = mergeSortedRangeFuzzy(xrange1, nseg, xranges, xmseg, minGapFill, &xcov);
    
      aln = alns + order[i].which;
      nseg = 0;
      while (aln)
        { range = yrange1 + nseg;
          range->beg = aln->bbpos;
          range->end = aln->bepos;
          nseg++;
          aln = aln->next;
        }
      nseg  = mergeRangeFuzzy(yrange1, nseg, 0, UNSORTED);
      ylen  = rangeSetSize(yrange1, nseg);
      ynseg = mergeSortedRangeFuzzy(yrange1, nseg, yranges, ymseg, minGapFill, &ycov);

      // filter if [either or both?] exceeds maxOverlap
      if (xcov > xlen * maxOverlap || ycov > ylen * maxOverlap)
        alns[order[i].which].top = 0;
      else
        { xmseg = xnseg;
          memcpy(xranges, xrange1, sizeof(RANGE) * xmseg);
          ymseg = ynseg;
          memcpy(yranges, yrange1, sizeof(RANGE) * ymseg);
        }
    }
}

//  Read next line into a buffer and return a pointer to the buffer
//    the length of the line.  NB: replaces '\n' with '\0'.

typedef struct
  { char *buffer;
    int   bmax;
  } Line_Bundle;

static char *read_line(void *input, char *name, Line_Bundle *lb)
{ char *buffer = lb->buffer;
  int   bmax   = lb->bmax;
  int   len;

  if (bmax == 0)
    { bmax = 500;
      buffer = (char *) malloc(bmax);
      if (buffer == NULL)
        { fprintf(stderr,"%s: Out of memory reading %s\n",Prog_Name,name);
          exit (1);
        }
    }

  if (fgets(buffer,bmax,input) == NULL)
    { if (feof(input))
        { free(buffer);
          bmax = 0;
          return (NULL);
        }
      fprintf(stderr,"%s: Could not read next line of file %s (offset %lld)\n",
                     Prog_Name,name,(int64) ftello(input));
      exit (1);
    }

  len = strlen(buffer);
  while (len > 0 && buffer[len-1] != '\n' && !feof(input))
    { bmax = ((int) (1.4*bmax)) + 100;
      buffer = (char *) realloc(buffer,bmax);
      if (buffer == NULL)
        { fprintf(stderr,"%s: Out of memory reading %s\n",Prog_Name,name);
          exit (1);
        }
      if (fgets(buffer+len,bmax-len,input) == NULL)
        { if (feof(input))      //  last line without new-line: accept it as is
            break;
          fprintf(stderr,"%s: Could not read next line of file %s (offset %lld)\n",
                         Prog_Name,name,(int64) ftello(input));
          exit (1);
        }
      len += strlen(buffer+len);
    }
  if (len > 0 && buffer[len-1] == '\n')
    buffer[--len] = '\0';

  lb->bmax   = bmax;
  lb->buffer = buffer;

  return (buffer);
}

static int *getFullSequenceIndex(int NSCAFF, char *HEADER, GDB *GDB)
{ int s;
  char *sptr, *eptr;
  int *seqIdx = NULL;

  seqIdx = Malloc(sizeof(int)*NSCAFF, "Allocating refidx array");
  if (seqIdx == NULL)
    return (NULL);
  for (s = 0; s < NSCAFF; s++)
    { sptr = HEADER + GDB->scaffolds[s].hoff;
      for (eptr = sptr; *eptr != '\0'; eptr++)
        if (isspace(*eptr))
          break;
      *eptr = '\0';
      seqIdx[s] = s+1;
    }
  return (seqIdx);
}

static int *getSequenceIndex(char *seqFile, int NSCAFF, char *HEADER, GDB* GDB)
{ if (!seqFile) return (getFullSequenceIndex(NSCAFF, HEADER, GDB));
  
  int s, index;
  Line_Bundle _lb = { NULL, 0 }, *lb = &_lb;   //  initialised: cleanup may run before the first read
  char *sptr, *eptr;
  Hash_Table *shash = NULL;
  int *seqIdx = NULL;
  FILE *sFile = NULL;
  
  shash = New_Hash_Table(NSCAFF,0);
  for (s = 0; s < NSCAFF; s++)
    { sptr = HEADER + GDB->scaffolds[s].hoff;
      for (eptr = sptr; *eptr != '\0'; eptr++)
        if (isspace(*eptr))
          break;
      *eptr = '\0';
      if (Hash_Lookup(shash,sptr) < 0)
        Hash_Add(shash,sptr);
      else
        fprintf(stderr,"%s: skip duplicate scaffold name: %s\n",Prog_Name,sptr);
    }
  
  sFile = fopen(seqFile, "r");
  if (!sFile)
    { fprintf(stderr, "%s: cannot open file to read: %s\n",Prog_Name,seqFile);
      goto cleanup;
    }

  seqIdx = Malloc(sizeof(int)*NSCAFF, "Allocating refidx array");
  if (seqIdx == NULL)
    goto cleanup;
  for (s = 0; s < NSCAFF; s++)
    seqIdx[s] = 0;
  s = 0;
  lb->bmax = 0;
  while ((sptr = read_line(sFile, seqFile, lb)) != NULL)
    { while (isspace(*sptr))
        sptr++;
      if (*sptr == '\0' || *sptr == '#')     //  blank line or comment
        continue;
      for (eptr = sptr; *eptr != '\0'; eptr++)
        if (isspace(*eptr))
          break;
      *eptr = '\0';
      if ((index = Hash_Lookup(shash,sptr)) < 0)
        { fprintf(stderr,"%s: scaffold does not exist: %s\n",Prog_Name,sptr);
          goto cleanup;
        }
      else if (seqIdx[index])
        fprintf(stderr,"%s: skip duplicate scaffold name: %s\n",Prog_Name,sptr);
      else
        seqIdx[index] = ++s;
    }
  fclose(sFile);
  Free_Hash_Table(shash);
  
  return (seqIdx);

cleanup:
  if (sFile) fclose(sFile);
  if (seqIdx) free(seqIdx);
  if (lb->bmax) free(lb->buffer); 
  if (shash) Free_Hash_Table(shash);
  
  return (NULL);
}

typedef struct
  { OneFile *input;
    OneFile *output;
    int64    beg;
    int64    end;
    ALIGN   *alns;
    int64    naln;
  } AlnPacket;

static void *readAlnBlock(void *_packet)
{ AlnPacket  *packet  = (AlnPacket *) _packet;
  int64       beg     = packet->beg;
  int64       end     = packet->end;
  ALIGN      *aln     = packet->alns;
  OneFile    *input   = packet->input;
  Overlap    _ovl, *ovl = &_ovl;

  //  For each alignment do

  if (!oneGoto (input, 'A', beg+1))
    { fprintf(stderr,"%s: Could not locate to object %lld in 1aln file\n",Prog_Name,beg+1);
      exit (1);
    }
  oneReadLine(input);

  { int64 i;
    int   aread, bread;
    int64 apulse, bpulse;
    int64 boff;
    double  sdiff;
    
    for (i = beg; i < end; i++, aln++)
      { // read i-th alignment record 
        if (input->lineType != 'A')
          { fprintf(stderr,"%s: Failed to be at start of alignment\n",Prog_Name);
            exit (1);
          }
        
        Read_Aln_Overlap(input,ovl);
        Skip_Aln_Trace(input);

        aread  = ovl->aread;
        bread  = ovl->bread;
        sdiff  = ovl->path.diffs;
        apulse = ACONTIG[aread].sbeg;
        bpulse = BCONTIG[bread].sbeg;
        aln->aread = ACONTIG[aread].scaf;
        aln->bread = BCONTIG[bread].scaf;
        aln->abpos = ovl->path.abpos + apulse;
        aln->aepos = ovl->path.aepos + apulse;
        if (COMP(ovl->flags))
          { boff = bpulse + BCONTIG[bread].clen;
            aln->bbpos = boff - ovl->path.bepos;
            aln->bepos = boff - ovl->path.bbpos;
            aln->rev = 1;
          }
        else
          { aln->bbpos = ovl->path.bbpos + bpulse;
            aln->bepos = ovl->path.bepos + bpulse;
            aln->rev = 0;
          }
        aln->mlen  = alnSize(aln);
        aln->sdiff = sdiff / aln->mlen;
        aln->score = 0;
        aln->top   = 1;
        aln->next  = NULL;
        aln->which = i;
      }
  }

  return (NULL);
}

//  Copy alignment 'which' (all its lines) from input to output; group ('a') and
//    spacing ('p') lines of the input are dropped as chains are regrouped here

static void copyAlignment(OneFile *input, OneFile *output, uint32 which)
{ if (!oneGoto(input, 'A', which+1))
    { fprintf(stderr,"%s: Can't locate to object %u in aln file\n",Prog_Name,which+1);
      exit (1);
    }
  oneReadLine(input);
  memcpy(output->field,input->field,fieldSize[(int) input->lineType]);
  oneWriteLine(output,input->lineType,oneLen(input),oneString(input));
  while (oneReadLine(input) && input->lineType != 'A')
    { if (input->lineType == 'a' || input->lineType == 'p')
        continue;
      memcpy(output->field,input->field,fieldSize[(int) input->lineType]);
      oneWriteLine(output,input->lineType,oneLen(input),oneString(input));
    }
}

typedef struct
  { ALIGN *head;
    int64  abeg;
  } ChainRef;

static int chainRefOrder(const void *a, const void *b)
{ ChainRef *x = (ChainRef *) a;
  ChainRef *y = (ChainRef *) b;

  if (x->head->aread != y->head->aread)
    return ((x->head->aread > y->head->aread) - (x->head->aread < y->head->aread));
  if (x->abeg != y->abeg)
    return ((x->abeg > y->abeg) - (x->abeg < y->abeg));
  if (x->head->bread != y->head->bread)
    return ((x->head->bread > y->head->bread) - (x->head->bread < y->head->bread));
  return ((x->head->which > y->head->which) - (x->head->which < y->head->which));
}

static int alnNodeOrder(const void *a, const void *b)
{ int64  xm, ym;
  AlnNode *x = (AlnNode *) a;
  AlnNode *y = (AlnNode *) b;
  
  xm = x->abpos;
  ym = y->abpos;

  if (xm == ym)
    { xm = x->aepos;
      ym = y->aepos;
    } else return ((xm > ym) - (xm < ym));

  if (xm == ym)
    { xm = x->bbpos;
      ym = y->bbpos;
    } else return ((xm > ym) - (xm < ym));

  if (xm == ym) 
    { xm = x->bepos;
      ym = y->bepos;
    }

  if (xm == ym)
    { xm = x->which;
      ym = y->which;
    }

  return ((xm > ym) - (xm < ym));
}

typedef struct
  { int tid;
    int64 njob;
    int      *swaps;
    uint64   *index;
    RANGE    *arngs;
    RANGE    *brngs;
    RANGE    *xrngs;
    RANGE    *yrngs;
    DBLOrder *csort;
    AlnNode  *nodes;
    int       maxGapSize;
    double    maxGapFrac;
    double    gapPenalty;
    double    maxOverlap;
    double    minGapFill;
    double    maxZDrop;
  } ChainPacket;

static void *adaptiveChain(void *_packet)
{ ChainPacket *packet;
  ALIGN *alns, *aln;
  DBLOrder *csort;
  AlnNode  *nodes, *root, *next;
  uint64 *index;
  int *swaps;
  RANGE *arngs, *brngs, *xrngs, *yrngs;
  int maxGapSize;
  double maxGapFrac, maxZDrop, gapPenalty, maxOverlap, minGapFill;
  int64 slen;
  int64 j, njob;
  int i, r, acnt, ccnt, cnts, revs, abeg, nchain, updated, tid;
    
  packet = (ChainPacket *)_packet;
  csort = packet->csort;
  nodes = packet->nodes;
  index = packet->index;
  swaps = packet->swaps;
  arngs = packet->arngs;
  brngs = packet->brngs;
  xrngs = packet->xrngs;
  yrngs = packet->yrngs;
  maxGapSize = packet->maxGapSize;
  maxGapFrac = packet->maxGapFrac;
  gapPenalty = packet->gapPenalty;
  maxOverlap = packet->maxOverlap;
  minGapFill = packet->minGapFill;
  maxZDrop = packet->maxZDrop;
  tid  = packet->tid;
  njob = packet->njob;

  for (j = 0; j < njob; j++)
    { if (j % NTHREADS != tid) continue;
      
      alns = ALIGNS + (index[j] >> 32);
      cnts = (uint32) index[j];
      slen = BSCAFFS[alns->bread].slen; // bread length

      revs = 0;
      for (i = 0, aln = alns; i < cnts; i++, aln++)
        if (aln->rev)
          revs++;

      // local chaining with KDtree
      // both forward and reverse strand
      for (r = 0; r < 2; r++)
        { if (r) 
            { abeg = cnts - revs;
              acnt = revs;
            }
          else
            { abeg = 0;
              acnt = cnts - revs;
            }
          if (!acnt) continue;
          updated = 1;
          while (updated) 
            { // make KDtree nodes
              ccnt = 0;
              for (i = abeg, aln = alns + abeg; i < abeg + acnt; i++, aln++) 
                { if (!aln->top) continue;
                  // aln is the first node of a chain
                  makeAlnNode(aln, slen, i, arngs, brngs, nodes+(ccnt++));
                }
              
              if (!ccnt) break;

              // sort tree nodes
              qsort(nodes, ccnt, sizeof(AlnNode), alnNodeOrder);

              // bulid KDtree
              for (i = 0; i < ccnt; i++)
                swaps[i] = i;
              root = buildKDTree(nodes, swaps, 0, ccnt-1, 0);

              // build chains
              for (i = 0; i < ccnt; i++) 
                { buildKDTreeChain(root, nodes+i, maxGapSize, maxGapFrac, gapPenalty, 0);
                  nodes[i].type = LINK;
                }

              // pop chains
              popKDtreeChain(nodes, ccnt, csort, maxZDrop, gapPenalty);

              // map chaining results back to alignment objects
              nchain = 0;
              for (i = 0; i < ccnt; i++) 
                { if (nodes[i].type != HEAD)
                    continue;
                  aln = alns + nodes[i].which;
                  aln->score = nodes[i].score;
                  next = nodes[i].next;
                  while (next) 
                    { // navigate to the last element of alignment chain
                      while (aln->next) aln = aln->next;
                      aln->next = alns + next->which;
                      aln = aln->next;
                      aln->top = 0;
                      next = next->next;
                    }
                  nchain++;
                }

              // check if updated
              // all nodes should be HEAD if no updates
              updated = (nchain != ccnt);

              if (VERBOSE)
                fprintf(stderr, "tid=%d, job %lld/%lld, strand=%c, aln=%d, chain=%d\n", 
                  tid, j+1, njob, r? '-' : '+', cnts, nchain);
            }
        }

      // local chain filtering
      filterChain(alns, cnts, maxOverlap, minGapFill, csort, arngs, brngs, xrngs, yrngs);
      
      
#if 0
#define MIN_CHAIN_SCORE 1000000
      { //  Some chaining results
        for (i = 0, aln = alns; i < cnts; i++, aln++)
          { if (!aln->top || aln->score < MIN_CHAIN_SCORE)
              continue;
            fprintf(stderr, "chain %s %s (%c) score=%.1f\n", 
              AHEADER+ASCAFFS[aln->aread].hoff,
              BHEADER+BSCAFFS[aln->bread].hoff,
              aln->rev? '-' : '+',
              aln->score);
            int k = 0;
            ALIGN *a = aln;
            while (a) 
              { fprintf(stderr, "%4d: %8lld %8lld %8lld %8lld\n", k++, a->abpos, a->aepos, a->bbpos, a->bepos);
                a = a->next;
              }
          }
      }
#endif
      // local chain filtering
    }

  return (NULL);
}

static int64 parseNum(const char *str, char **q)
{ double x;
	char *p;
	x = strtod(str, &p);
	if (*p == 'G' || *p == 'g') x *= 1e9, ++p;
	else if (*p == 'M' || *p == 'm') x *= 1e6, ++p;
	else if (*p == 'K' || *p == 'k') x *= 1e3, ++p;
	if (q) *q = p;
	return ((int64) (x + .499));
}

static int alnOrder(const void *a, const void *b)
{ ALIGN   *x, *y;
  int64   xm, ym;

  x = (ALIGN *) a;
  y = (ALIGN *) b;

  xm = x->aread;
  ym = y->aread;

  if (xm == ym) 
    { xm = x->bread;
      ym = y->bread;
    } else return ((xm > ym) - (xm < ym));

  if (xm == ym) 
    { xm = x->rev;
      ym = y->rev;
    } else return ((xm > ym) - (xm < ym));
  
  if (xm == ym) 
    { xm = x->abpos;
      ym = y->abpos;
    } else return ((xm > ym) - (xm < ym));
  
  if (xm == ym) 
    { xm = x->aepos;
      ym = y->aepos;
    } else return ((xm > ym) - (xm < ym));
  
  if (xm == ym) 
    { xm = x->bbpos;
      ym = y->bbpos;
    } else return ((xm > ym) - (xm < ym));
  
  if (xm == ym) 
    { xm = x->bepos;
      ym = y->bepos;
    }

  if (xm == ym)
    { xm = x->which;
      ym = y->which;
    }

  return ((xm > ym) - (xm < ym));
}

static int scafPairSOrder(const void *a, const void *b)
{ ScafPair *x, *y;
  int64 xm, ym;
  
  x = (ScafPair *) a;
  y = (ScafPair *) b;

  xm = x->mlen;
  ym = y->mlen;

  if (xm == ym)
    { xm = x->aread;
      ym = y->aread;
    }
  else return ((xm < ym) - (xm > ym));

  if (xm == ym)
    { xm = x->bread;
      ym = y->bread;
    }
  
  return ((xm > ym) - (xm < ym));
}

static int scafPairAOrder(const void *a, const void *b)
{ ScafPair *x, *y;
  
  x = (ScafPair *) a;
  y = (ScafPair *) b;

  if (x->index != y->index)
    return ((x->index > y->index) - (x->index < y->index));

  return ((x->mpos > y->mpos) - (x->mpos < y->mpos));
}

static int scafPairBOrder(const void *a, const void *b)
{ ScafPair *x, *y;
  int64 xm, ym;
  
  x = (ScafPair *) a;
  y = (ScafPair *) b;

  xm = x->bread;
  ym = y->bread;
  
  if (xm == ym)
    { xm = x->size;
      ym = y->size;
    }
  else return ((xm > ym) - (xm < ym));

  if (xm == ym)
    return ((x->aread > y->aread) - (x->aread < y->aread));
  return ((xm < ym) - (xm > ym));
}

// static int intOrder(const void *a, const void *b) { return (*(int *)a - *(int *)b); }

#define GF_MAX_OVL    .1
#define GF_SLACK      10000
#define GF_MAX_BSPAN  2000000

typedef struct
  { int    n, m;
    RANGE *a;
  } RangeSet;

static int64 rsOverlap(RangeSet *s, int64 x, int64 y)
{ int lo, hi, mid;
  int64 c;

  lo = 0;
  hi = s->n;
  while (lo < hi)
    { mid = (lo + hi) / 2;
      if (s->a[mid].end <= x)
        lo = mid + 1;
      else
        hi = mid;
    }
  c = 0;
  for ( ; lo < s->n && s->a[lo].beg < y; lo++)
    c += (s->a[lo].end < y ? s->a[lo].end : y) - (s->a[lo].beg > x ? s->a[lo].beg : x);
  return (c);
}

static void rsAdd(RangeSet *s, int64 x, int64 y)
{ int lo, hi, mid, j, k;

  lo = 0;
  hi = s->n;
  while (lo < hi)
    { mid = (lo + hi) / 2;
      if (s->a[mid].end < x)
        lo = mid + 1;
      else
        hi = mid;
    }
  for (j = lo; j < s->n && s->a[j].beg <= y; j++)
    { if (s->a[j].beg < x) x = s->a[j].beg;
      if (s->a[j].end > y) y = s->a[j].end;
    }
  k = j - lo;
  if (k == 0)
    { if (s->n == s->m)
        { s->m = s->m ? 2 * s->m : 16;
          s->a = (RANGE *) Realloc(s->a, sizeof(RANGE) * s->m, "Range set");
          if (s->a == NULL)
            exit (1);
        }
      memmove(s->a + lo + 1, s->a + lo, sizeof(RANGE) * (s->n - lo));
      s->n += 1;
    }
  else if (k > 1)
    { memmove(s->a + lo + 1, s->a + j, sizeof(RANGE) * (s->n - j));
      s->n -= k - 1;
    }
  s->a[lo].beg = x;
  s->a[lo].end = y;
}

static int alnPtrAOrder(const void *a, const void *b)
{ ALIGN *x = *((ALIGN **) a);
  ALIGN *y = *((ALIGN **) b);

  if (x->abpos != y->abpos)
    return ((x->abpos > y->abpos) - (x->abpos < y->abpos));
  if (x->aepos != y->aepos)
    return ((x->aepos > y->aepos) - (x->aepos < y->aepos));
  return ((x->which > y->which) - (x->which < y->which));
}

static int alnPtrLOrder(const void *a, const void *b)
{ ALIGN *x = *((ALIGN **) a);
  ALIGN *y = *((ALIGN **) b);
  int64 lx = x->aepos - x->abpos;
  int64 ly = y->aepos - y->abpos;

  if (lx != ly)
    return ((lx < ly) - (lx > ly));        // longest first
  return ((x->which > y->which) - (x->which < y->which));
}

static void markKept(ALIGN *alns, int64 acnt, char *kept)
{ int64  j;
  ALIGN *aln;

  memset(kept, 0, acnt);
  for (j = 0; j < acnt; j++)
    if (alns[j].top)
      for (aln = alns + j; aln != NULL; aln = aln->next)
        kept[aln - alns] = 1;
}

static RangeSet *newRangeSets(int n)
{ RangeSet *sets;

  sets = (RangeSet *) Malloc(sizeof(RangeSet) * n, "Coverage range sets");
  if (sets == NULL)
    exit (1);
  memset(sets, 0, sizeof(RangeSet) * n);
  return (sets);
}

static void freeRangeSets(RangeSet *sets, int n)
{ int i;

  for (i = 0; i < n; i++)
    free(sets[i].a);
  free(sets);
}

static int64 maxPairCount(ScafPair *pairs, int64 npair)
{ int64 i, maxcnt;

  maxcnt = 1;
  for (i = 0; i < npair; i++)
    if ((uint32) pairs[i].index > maxcnt)
      maxcnt = (uint32) pairs[i].index;
  return (maxcnt);
}

//  Sequence covered by the kept chains of all selected pairs

static double addKeptCoverage(ScafPair *pairs, int64 npair, RangeSet *setA, RangeSet *setB)
{ ALIGN *alns, *aln;
  char  *kept;
  int64  i, j, acnt, tlen;
  double tdif;

  kept = (char *) Malloc(maxPairCount(pairs, npair), "Kept flags");
  if (kept == NULL)
    exit (1);
  tlen = 0;
  tdif = 0.;
  for (i = 0; i < npair; i++)
    { alns = ALIGNS + (pairs[i].index >> 32);
      acnt = (uint32) pairs[i].index;
      markKept(alns, acnt, kept);
      for (j = 0; j < acnt; j++)
        if (kept[j])
          { aln = alns + j;
            rsAdd(setA + aln->aread, aln->abpos, aln->aepos);
            rsAdd(setB + aln->bread, aln->bbpos, aln->bepos);
            tlen += aln->mlen;
            tdif += aln->sdiff * aln->mlen;
          }
    }
  free(kept);
  return (tlen > 0 ? tdif / tlen : 0.);
}

//  Sequence covered by all chains currently kept (selected pairs and rescued chains)

static void addAllKeptCoverage(RangeSet *setA, RangeSet *setB)
{ ALIGN *aln;
  int64  i;

  for (i = 0; i < NALIGN; i++)
    if (ALIGNS[i].top)
      for (aln = ALIGNS + i; aln != NULL; aln = aln->next)
        { rsAdd(setA + aln->aread, aln->abpos, aln->aepos);
          rsAdd(setB + aln->bread, aln->bbpos, aln->bepos);
        }
}

typedef struct
  { ALIGN *head;
    int64  size;
  } HeadSize;

static int headSizeOrder(const void *a, const void *b)
{ HeadSize *x = (HeadSize *) a;
  HeadSize *y = (HeadSize *) b;

  if (x->size != y->size)
    return ((x->size < y->size) - (x->size > y->size));
  return ((x->head->which > y->head->which) - (x->head->which < y->head->which));
}

static int64 chainRescue(ALIGN **heads, int64 nhead, RangeSet *setA, RangeSet *setB,
                         int64 minSize, double maxDiff, int64 *rescued)
{ HeadSize *hs;
  RANGE    *ar, *br;
  ALIGN    *aln;
  int64     i, k, n, nh, maxlen, la, lb, oa, ob, nres, bres, tlen;
  int       na, nb;
  double    tdif;

  if (nhead == 0)
    { *rescued = 0;
      return (0);
    }

  maxlen = 1;
  for (i = 0; i < nhead; i++)
    { for (n = 0, aln = heads[i]; aln != NULL; aln = aln->next)
        n += 1;
      if (n > maxlen)
        maxlen = n;
    }
  hs = (HeadSize *) Malloc(sizeof(HeadSize) * nhead, "Rescue chain sizes");
  ar = (RANGE *) Malloc(sizeof(RANGE) * maxlen, "Rescue A ranges");
  br = (RANGE *) Malloc(sizeof(RANGE) * maxlen, "Rescue B ranges");
  if (hs == NULL || ar == NULL || br == NULL)
    exit (1);

  nh = 0;
  for (i = 0; i < nhead; i++)
    { tlen = 0;
      tdif = 0.;
      for (aln = heads[i]; aln != NULL; aln = aln->next)
        { tlen += aln->mlen;
          tdif += aln->sdiff * aln->mlen;
        }
      if (tlen == 0 || tdif / tlen > maxDiff)
        continue;
      collectChainRanges(heads[i], 0, ar, br, 0, &na, &nb);
      la = rangeSetSize(ar, na);
      lb = rangeSetSize(br, nb);
      if (la < minSize || lb < minSize)
        continue;
      hs[nh].head = heads[i];
      hs[nh].size = (la < lb ? la : lb);
      nh += 1;
    }
  qsort(hs, nh, sizeof(HeadSize), headSizeOrder);

  nres = bres = 0;
  for (i = 0; i < nh; i++)
    { aln = hs[i].head;
      collectChainRanges(aln, 0, ar, br, 0, &na, &nb);
      la = rangeSetSize(ar, na);
      lb = rangeSetSize(br, nb);
      oa = ob = 0;
      for (k = 0; k < na; k++)
        oa += rsOverlap(setA + aln->aread, ar[k].beg, ar[k].end);
      for (k = 0; k < nb; k++)
        ob += rsOverlap(setB + aln->bread, br[k].beg, br[k].end);
      if (oa > GF_MAX_OVL * la || ob > GF_MAX_OVL * lb)
        continue;
      for (k = 0; k < na; k++)
        rsAdd(setA + aln->aread, ar[k].beg, ar[k].end);
      for (k = 0; k < nb; k++)
        rsAdd(setB + aln->bread, br[k].beg, br[k].end);
      aln->top = 1;
      nres += 1;
      for ( ; aln != NULL; aln = aln->next)
        bres += aln->mlen;
    }

  free(hs);
  free(ar);
  free(br);

  *rescued = bres / 2;
  return (nres);
}

static int64 gapFill(ScafPair *pairs, int64 npair, RangeSet *setA, RangeSet *setB, int64 *rescued)
{ ALIGN   **anch, **cand, *alns, *aln, *prv, *nxt;
  char     *kept;
  int64     i, j, acnt, maxcnt, na, nc, lo, hi, mid, nres, bres;
  int64     la, lb, blo, bhi;

  maxcnt = maxPairCount(pairs, npair);
  kept = (char *) Malloc(maxcnt, "Gap-fill kept flags");
  anch = (ALIGN **) Malloc(sizeof(ALIGN *) * maxcnt, "Gap-fill anchors");
  cand = (ALIGN **) Malloc(sizeof(ALIGN *) * maxcnt, "Gap-fill candidates");
  if (kept == NULL || anch == NULL || cand == NULL)
    exit (1);

  nres = bres = 0;
  for (i = 0; i < npair; i++)
    { alns = ALIGNS + (pairs[i].index >> 32);
      acnt = (uint32) pairs[i].index;
      markKept(alns, acnt, kept);
      na = nc = 0;
      for (j = 0; j < acnt; j++)
        if (kept[j])
          anch[na++] = alns + j;
        else
          cand[nc++] = alns + j;
      if (na < 2 || nc == 0)
        continue;
      qsort(anch, na, sizeof(ALIGN *), alnPtrAOrder);
      qsort(cand, nc, sizeof(ALIGN *), alnPtrLOrder);

      for (j = 0; j < nc; j++)
        { aln = cand[j];
          la  = aln->aepos - aln->abpos;
          lb  = aln->bepos - aln->bbpos;
          if (la <= 0 || lb <= 0)
            continue;
          if (rsOverlap(setA + aln->aread, aln->abpos, aln->aepos) > GF_MAX_OVL * la ||
              rsOverlap(setB + aln->bread, aln->bbpos, aln->bepos) > GF_MAX_OVL * lb)
            continue;

          //  flanking anchors on A
          lo = 0;
          hi = na;
          while (lo < hi)
            { mid = (lo + hi) / 2;
              if (anch[mid]->abpos < aln->abpos)
                lo = mid + 1;
              else
                hi = mid;
            }
          if (lo == 0 || lo == na)
            continue;
          prv = anch[lo-1];
          nxt = anch[lo];

          //  must sit within the B range bridged by the two anchors
          if (llabs((long long) (nxt->bbpos - prv->bepos)) > GF_MAX_BSPAN &&
              llabs((long long) (prv->bbpos - nxt->bepos)) > GF_MAX_BSPAN)
            continue;
          blo = (prv->bbpos < nxt->bbpos ? prv->bbpos : nxt->bbpos) - GF_SLACK;
          bhi = (prv->bepos > nxt->bepos ? prv->bepos : nxt->bepos) + GF_SLACK;
          if (aln->bbpos < blo || aln->bepos > bhi)
            continue;

          //  accept as a single-alignment chain
          rsAdd(setA + aln->aread, aln->abpos, aln->aepos);
          rsAdd(setB + aln->bread, aln->bbpos, aln->bepos);
          aln->top  = 1;
          aln->next = NULL;
          nres += 1;
          bres += aln->mlen;
        }
    }

  free(kept);
  free(anch);
  free(cand);

  *rescued = bres / 2;
  return (nres);
}

//  Alignment-level exclusivity after global one-to-one chaining
//    Kept alignments are ranked by the score of their chain, then by size; an alignment
//    is dropped if at least exclFrac of its span on A or on B is already claimed by a
//    higher-ranked alignment anywhere in the genome. This removes redundant copies
//    (contained alignments, duplicated loci) left inside or between selected pairs.
//    Chains are relinked so that their surviving members stay grouped.

typedef struct
  { ALIGN *aln;
    double cscore;
  } AlnRank;

static int alnRankOrder(const void *a, const void *b)
{ AlnRank *x = (AlnRank *) a;
  AlnRank *y = (AlnRank *) b;

  if (x->cscore != y->cscore)
    return ((x->cscore < y->cscore) - (x->cscore > y->cscore));
  if (x->aln->mlen != y->aln->mlen)
    return ((x->aln->mlen < y->aln->mlen) - (x->aln->mlen > y->aln->mlen));
  return ((x->aln->which > y->aln->which) - (x->aln->which < y->aln->which));
}

static int64 exclusiveFilter(double exclFrac, int64 *dropsize)
{ AlnRank  *rank;
  ALIGN   **heads, *aln, *nxt, *first, *prev;
  RangeSet *setA, *setB;
  char     *drop;
  int64     i, n, nh, nd, bd, la, lb;

  nh = n = 0;
  for (i = 0; i < NALIGN; i++)
    if (ALIGNS[i].top)
      { nh += 1;
        for (aln = ALIGNS + i; aln != NULL; aln = aln->next)
          n += 1;
      }
  *dropsize = 0;
  if (n == 0)
    return (0);

  rank  = (AlnRank *) Malloc(sizeof(AlnRank) * n, "Exclusivity ranks");
  heads = (ALIGN **) Malloc(sizeof(ALIGN *) * nh, "Exclusivity heads");
  drop  = (char *) Malloc(NALIGN, "Exclusivity flags");
  if (rank == NULL || heads == NULL || drop == NULL)
    exit (1);
  memset(drop, 0, NALIGN);

  nh = n = 0;
  for (i = 0; i < NALIGN; i++)
    if (ALIGNS[i].top)
      { heads[nh++] = ALIGNS + i;
        for (aln = ALIGNS + i; aln != NULL; aln = aln->next)
          { rank[n].aln    = aln;
            rank[n].cscore = ALIGNS[i].score;
            n += 1;
          }
      }
  qsort(rank, n, sizeof(AlnRank), alnRankOrder);

  setA = newRangeSets(NASCAFF);
  setB = newRangeSets(NBSCAFF);
  nd = bd = 0;
  for (i = 0; i < n; i++)
    { aln = rank[i].aln;
      la  = aln->aepos - aln->abpos;
      lb  = aln->bepos - aln->bbpos;
      if (la > 0 && lb > 0 &&
          (rsOverlap(setA + aln->aread, aln->abpos, aln->aepos) >= exclFrac * la ||
           rsOverlap(setB + aln->bread, aln->bbpos, aln->bepos) >= exclFrac * lb))
        { drop[aln - ALIGNS] = 1;
          nd += 1;
          bd += aln->mlen;
          continue;
        }
      rsAdd(setA + aln->aread, aln->abpos, aln->aepos);
      rsAdd(setB + aln->bread, aln->bbpos, aln->bepos);
    }
  freeRangeSets(setA, NASCAFF);
  freeRangeSets(setB, NBSCAFF);

  //  relink chains without the dropped members; first survivor becomes the head
  for (i = 0; i < nh; i++)
    { aln = heads[i];
      aln->top = 0;
      first = prev = NULL;
      for ( ; aln != NULL; aln = nxt)
        { nxt = aln->next;
          if (drop[aln - ALIGNS])
            continue;
          if (first == NULL)
            first = aln;
          else
            prev->next = aln;
          prev = aln;
        }
      if (first != NULL)
        { prev->next   = NULL;
          first->top   = 1;
          first->score = heads[i]->score;
        }
    }

  free(rank);
  free(heads);
  free(drop);

  *dropsize = bd / 2;
  return (nd);
}

//  Coverage statistics of the output: bases of each genome covered by at least one
//    alignment (total) and by exactly one (unique), relative to its non-N sequence.
//    u holds the union of the alignments seen so far, d the bases covered twice or more.

static void coverageAdd(RangeSet *u, RangeSet *d, int64 x, int64 y)
{ int   lo, hi, mid;
  int64 b, e;

  lo = 0;
  hi = u->n;
  while (lo < hi)
    { mid = (lo + hi) / 2;
      if (u->a[mid].end <= x)
        lo = mid + 1;
      else
        hi = mid;
    }
  for ( ; lo < u->n && u->a[lo].beg < y; lo++)
    { b = (u->a[lo].beg > x ? u->a[lo].beg : x);
      e = (u->a[lo].end < y ? u->a[lo].end : y);
      if (e > b)
        rsAdd(d, b, e);
    }
  rsAdd(u, x, y);
}

static int64 rangeSetsTotal(RangeSet *sets, int n)
{ int   i, j;
  int64 t;

  t = 0;
  for (i = 0; i < n; i++)
    for (j = 0; j < sets[i].n; j++)
      t += sets[i].a[j].end - sets[i].a[j].beg;
  return (t);
}

static int64 selectedLength(int *seqIdx, GDB_CONTIG *contigs, int ncontig)
{ int64 acgt;
  int   i;

  acgt = 0;
  for (i = 0; i < ncontig; i++)
    if (seqIdx[contigs[i].scaf])
      acgt += contigs[i].clen;
  return (acgt);
}

static void printCoverage(char *name, RangeSet *u, RangeSet *d, int nscaf, int64 acgt)
{ int64 cov, dup;

  cov = rangeSetsTotal(u, nscaf);
  dup = rangeSetsTotal(d, nscaf);
  fprintf(stderr, "%s: %s-genome:  %12lld non-N bases\n", Prog_Name, name, acgt);
  fprintf(stderr, "%s:    coverage  %12lld (%.2f%%)\n", Prog_Name, cov, acgt > 0 ? 100. * cov / acgt : 0.);
  fprintf(stderr, "%s:    uniquely  %12lld (%.2f%%)\n", Prog_Name, cov - dup, acgt > 0 ? 100. * (cov - dup) / acgt : 0.);
}

int main(int argc, char *argv[])
{ char     *CommandLine;

  OneFile  *input, *output;
  
  int       maxGapSize  = 10000;
  int       minGapFill  = 10000;
  double    maxGapFrac  = .1;
  double    gapPenalty  = .1;
  double    maxZDrop    = .1;
  double    maxOverlap  = .3;
  double    maxGlobOvl  = .3;
  int       minRescue   = 50000;
  double    maxDivRatio = 2.;
  double    exclFrac    = .9;
  double    alnFracCut  = -1.;  // default set later
  double    minAlnFrac  = .2;
  double    minSpnFrac  = .5;
  double    minCfScore  = .5;
  bool      globalOne   = false;
  bool      gapFilling  = true;
  bool      sortQuery   = false;
  int      *aRefIdx     = NULL;
  char     *aRefile     = NULL;
  int      *bRefIdx     = NULL;
  char     *bRefile     = NULL;
  char     *outfile     = NULL;
  char     *sFileOut    = NULL;
  int64     acgtA       = 0;
  int64     acgtB       = 0;

  ARRAY(uint64) _INDEX, *INDEX = &_INDEX;
  ARRAY_INIT(INDEX);
  int64 ALNMAX = 0;
  
  { int   n, i;
    char *c;

    n = 1; // need to be at least one to accommodate final '\0'
    for (i = 1; i < argc; i++)
      n += strlen(argv[i])+1;

    CommandLine = Malloc(n+1,"Allocating command string");
    if (CommandLine == NULL)
      exit (1);

    c = CommandLine;
    if (argc > 1)
      { c += sprintf(c,"%s",argv[1]);
        for (i = 2; i < argc; i++)
          c += sprintf(c," %s",argv[i]);
      }
    *c = '\0';
  }

  //  Process options

  { int    i, j, k;
    int    flags[128];
    char  *eptr;

    ARG_INIT("ALNchain")

    (void) flags;

    j = 1;
    for (i = 1; i < argc; i++)
      if (argv[i][0] == '-')
        switch (argv[i][1])
        { default:
            ARG_FLAGS("vGn")
            break;
          case 'g':
            maxGapSize = (int) parseNum(argv[i] + 2, &eptr);
            if (*eptr == ',' && strlen(eptr) > 1)
              maxGapFrac = atof(eptr + 1);
            break;
          case 'p':
            ARG_REAL(gapPenalty)
            break;
          case 'z':
            ARG_REAL(maxZDrop)
            break;
          case 'c':
            ARG_REAL(maxOverlap)
            break;
          case 'C':
            ARG_REAL(maxGlobOvl)
            break;
          case 'E':
            ARG_REAL(exclFrac)
            break;
          case 'D':
            ARG_REAL(maxDivRatio)
            break;
          case 'M':
            ARG_NON_NEGATIVE(minRescue,"Minimum rescued chain size")
            break;
          case 'f':
            ARG_REAL(alnFracCut)
            break;
          case 'm':
            ARG_POSITIVE(minGapFill,"Minimum gap fill size")
            break;
          case 'R':
            aRefile = argv[i] + 2;
            if (*aRefile == '\0')
              { fprintf(stderr, "%s: Empty refseq file name\n",Prog_Name);
                exit (1);
              }
            break;
          case 'Q':
            bRefile = argv[i] + 2;
            if (*bRefile == '\0')
              { fprintf(stderr, "%s: Empty qryseq file name\n",Prog_Name);
                exit (1);
              }
            break;
          case 'S':
            sortQuery = true;
            if (argv[i][2] == ':' && argv[i][3] != '\0')
              sFileOut = argv[i] + 3;
            break;
          case 'a':
            ARG_REAL(minAlnFrac)
            break;
          case 'x':
            ARG_REAL(minSpnFrac)
            break;
          case 's':
            ARG_REAL(minCfScore)
            break;
          case 'T':
            ARG_POSITIVE(NTHREADS,"Number of threads")
            break;
          case 'o':
            outfile = argv[i] + 2;
            if (*outfile == '\0')
              { fprintf(stderr,"%s: Empty output file name\n",Prog_Name);
                 exit (1);
              }
            break;
        }
      else
        argv[j++] = argv[i];
    argc = j;

    VERBOSE   = flags['v'];
    globalOne = flags['G'] || sortQuery;
    gapFilling = !flags['n'];
    if (alnFracCut < 0)
      alnFracCut = globalOne? 0. : .05;

    if (argc < 2)
      { fprintf(stderr,"\nUsage: %s %s\n",Prog_Name,Usage[0]);
        fprintf(stderr,"       %*s %s\n",(int) strlen(Prog_Name),"",Usage[1]);
        fprintf(stderr,"       %*s %s\n",(int) strlen(Prog_Name),"",Usage[2]);
        fprintf(stderr,"       %*s %s\n",(int) strlen(Prog_Name),"",Usage[3]);
        fprintf(stderr,"       %*s %s\n",(int) strlen(Prog_Name),"",Usage[4]);
        fprintf(stderr,"\n");
        fprintf(stderr,"      -g: maximum gap size for chaining\n");
        fprintf(stderr,"      -p: gap cost as a factor of size\n");
        fprintf(stderr,"      -z: score drop threshold for breaking a chain\n");
        fprintf(stderr,"      -c: maximum overlap fraction for chain filtering\n");
        fprintf(stderr,"      -m: minimum gap size for filling along a chain\n");
        fprintf(stderr,"      -f: alignment fraction to determine identity cutoff\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -G: global one-to-one chaining\n");
        fprintf(stderr,"        -C: maximum overlap fraction for global scaffold pair selection\n");
        fprintf(stderr,"        -M: minimum size of chains rescued from unselected pairs (0 = off)\n");
        fprintf(stderr,"        -D: maximum divergence of a rescued chain relative to the mean\n");
        fprintf(stderr,"        -E: drop an alignment if this fraction of it is covered\n");
        fprintf(stderr,"        -n: no gap-filling rescue after global chaining\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -S: sort queries by mapping positions on references\n");
        fprintf(stderr,"        -a: minimum fraction of alignment coverage\n");
        fprintf(stderr,"        -x: minimum fraction of alignment spanning\n");
        fprintf(stderr,"        -s: minimum confidence score of placement\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -R: reference sequence name list one per line\n");
        fprintf(stderr,"      -Q: query sequence name list one per line\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -T: number of threads to use\n");
        fprintf(stderr,"      -o: 1-code output file name\n");
        fprintf(stderr,"      -v: verbose mode\n");
        fprintf(stderr,"\n");

        exit (1);
      }
  }

  //  Initiate .1aln file reading and read header information

  { char      *path, *root, *pwd, *cpath;
    FILE      *test;
    char      *src1_name, *src2_name;
    int        TSPACE;
    
    pwd   = PathTo(argv[1]);
    root  = Root(argv[1],".1aln");
    path  = Catenate(pwd,"/",root,".1aln");
    input = open_Aln_Read(path,NTHREADS,&NALIGN,&TSPACE,&src1_name,&src2_name,&cpath);
    if (input == NULL)
      { fprintf(stderr,"%s: Could not open .1aln file: %s\n",Prog_Name,path);
        exit (1);
      }
    if (NALIGN == 0)
      { fprintf(stderr, "%s: Empty .1aln file: %s\n",Prog_Name,path);
        exit (1);
      }
    if (outfile == NULL)
      path = Catenate(pwd,"/",root,".chain.1aln");
    else
      { free(pwd);
        free(root);
        pwd  = PathTo(outfile);
        root = Root(outfile,".1aln");
        path = Catenate(pwd,"/",root,".1aln");
      }
    test = fopen(path,"w");
    if (test == NULL)
      { fprintf(stderr,"%s: Cannot open %s for output\n",Prog_Name,path);
        exit (1);
      }
    fclose(test);
    output = oneFileOpenWriteFrom(path,input,true,NTHREADS);
    if (output == NULL)
      { fprintf(stderr,"%s: Could not open .1aln file to write: %s\n",Prog_Name,path);
        exit (1);
      }
    oneAddProvenance(output,Prog_Name,VERSION,CommandLine);
    free(pwd);
    free(root);

    ISTWO = (src2_name != NULL);

    if (input->lineType == 'g')
      Read_Skeleton(input,src1_name,AGDB);
    else
      Get_GDB(AGDB,src1_name,cpath,0,NULL);
    if (ISTWO)
      { if (input->lineType == 'g')
          Read_Skeleton(input,src2_name,BGDB);
        else
          Get_GDB(BGDB,src2_name,cpath,0,NULL);
      }
    else
      BGDB = AGDB;

    free(cpath);
    free(src1_name);
    free(src2_name);

    NASCAFF  = AGDB->nscaff;
    NACONTIG = AGDB->ncontig;
    ASCAFFS  = AGDB->scaffolds;
    ACONTIG  = AGDB->contigs;
    AHEADER  = AGDB->headers;

    NBSCAFF  = BGDB->nscaff;
    NBCONTIG = BGDB->ncontig;
    BSCAFFS  = BGDB->scaffolds;
    BCONTIG  = BGDB->contigs;
    BHEADER  = BGDB->headers;
  }

  //  Get reference and query index
  { aRefIdx = getSequenceIndex(aRefile, NASCAFF, AHEADER, AGDB);
    bRefIdx = getSequenceIndex(bRefile, NBSCAFF, BHEADER, BGDB);
    if (!aRefIdx || !bRefIdx)
      { fprintf(stderr,"%s: failed to create sequence index files\n",Prog_Name);
        exit (1);
      }
    acgtA = selectedLength(aRefIdx, ACONTIG, NACONTIG);   //  non-N bp of listed sequences
    acgtB = selectedLength(bRefIdx, BCONTIG, NBCONTIG);
  }

  //  Get field sizes
  { int i;
    for (i = 0; i < 128;++i)
      if (input->info[i] != NULL)
        fieldSize[i] = input->info[i]->nField*sizeof(OneField);
  }

  //  Write global lines before 'A'
  //  Input will be placed at the first 'A' line

  { oneGoto(input,'A',0); // need this as open_Aln_Read advances to the first 'A' line
    while (oneReadLine(input) && input->lineType != 'A')
      { memcpy(output->field,input->field,fieldSize[(int) input->lineType]);
        oneWriteLine(output,input->lineType,oneLen(input),oneString(input));
      }
  }

  //  Load alignemnts

  { int64 p;
    AlnPacket *packets;
    pthread_t *threads;

    packets = Malloc(sizeof(AlnPacket)*NTHREADS, "threads params");
    threads = Malloc(sizeof(pthread_t)*NTHREADS, "threads memory");
    if (packets == NULL || threads == NULL)
      exit (1);

    //  Divide .1aln into NTHREADS parts

    ALIGNS = Malloc(sizeof(ALIGN)*NALIGN, "Allocating alignment array");
    for (p = 0; p < NTHREADS ; p++)
      { packets[p].beg = (p * NALIGN) / NTHREADS;
        if (p > 0)
          packets[p-1].end = packets[p].beg;
        packets[p].alns  = ALIGNS + packets[p].beg;
        packets[p].input = input  + p;
      }
    packets[NTHREADS-1].end = NALIGN;

    // Use NTHREADS to produce alignments for each part

    for (p = 1; p < NTHREADS; p++)
      pthread_create(threads+p,NULL,readAlnBlock,packets+p);
    readAlnBlock(packets);
    for (p = 1; p < NTHREADS; p++)
      pthread_join(threads[p],NULL);

    free(packets);
    free(threads);
  }

  //  Filter alignments by user sequence lists
  { int64 i;
    ALIGN *aln;
    aln = ALIGNS;
    for (i = 0; i < NALIGN; i++, aln++)
      if (!aRefIdx[aln->aread] || !bRefIdx[aln->bread])
        aln->top = 0;
  }

  //  Adaptive local chaining
  { int64 i, j, p, m;
    uint32 aread, bread;
    ALIGN *aln;
    ChainPacket *packets;
    pthread_t *threads;
    
    qsort(ALIGNS, NALIGN, sizeof(ALIGN), alnOrder);
    
    ARRAY_RESIZE(uint64, INDEX, 1<<20);
    ALNMAX = 0;
    aln = ALIGNS;
    aread = aln->aread;
    bread = aln->bread;
    j = 0;
    for (i = 0; i < NALIGN; i++)
      { if (aln->aread != aread || aln->bread != bread) 
          { m = i - j;
            if (m > ALNMAX) ALNMAX = m;
            ARRAY_PUSH(uint64, INDEX, (uint64) j << 32 | m);
            aread = aln->aread;
            bread = aln->bread;
            j = i;
          }
        aln++;
      }
    m = i - j;
    if (m > ALNMAX) ALNMAX = m;
    ARRAY_PUSH(uint64, INDEX, (uint64) j << 32 | m);
    
    packets = Malloc(sizeof(ChainPacket)*NTHREADS, "threads params");
    threads = Malloc(sizeof(pthread_t)*NTHREADS, "threads memory");
    if (packets == NULL || threads == NULL)
      exit (1);
    for (p = 0; p < NTHREADS; p++)
      { packets[p].tid   = p;
        packets[p].njob  = INDEX->n;
        packets[p].index = INDEX->a;
        packets[p].swaps = Malloc(sizeof(int)*ALNMAX,NULL);
        packets[p].csort = Malloc(sizeof(DBLOrder)*ALNMAX,NULL);
        packets[p].nodes = Malloc(sizeof(AlnNode)*ALNMAX,NULL);
        packets[p].arngs = Malloc(sizeof(RANGE)*ALNMAX,NULL);
        packets[p].brngs = Malloc(sizeof(RANGE)*ALNMAX,NULL);
        packets[p].xrngs = Malloc(sizeof(RANGE)*ALNMAX,NULL);
        packets[p].yrngs = Malloc(sizeof(RANGE)*ALNMAX,NULL);
        packets[p].maxGapFrac = maxGapFrac;
        packets[p].maxGapSize = maxGapSize;
        packets[p].gapPenalty = gapPenalty;
        packets[p].maxOverlap = maxOverlap;
        packets[p].minGapFill = minGapFill;
        packets[p].maxZDrop   = maxZDrop;
        if (packets[p].swaps == NULL || packets[p].csort == NULL ||
            packets[p].nodes == NULL || packets[p].arngs == NULL || 
            packets[p].brngs == NULL || packets[p].xrngs == NULL ||
            packets[p].yrngs == NULL)
            exit (1);
      }
    
    for (p = 1; p < NTHREADS; p++)
      pthread_create(threads+p,NULL,adaptiveChain,packets+p);
    adaptiveChain(packets);
    for (p = 1; p < NTHREADS; p++)
      pthread_join(threads[p],NULL);
    
    for (p = 0; p < NTHREADS; p++)
      { free(packets[p].swaps);
        free(packets[p].csort);
        free(packets[p].nodes);
        free(packets[p].arngs);
        free(packets[p].brngs);
        free(packets[p].xrngs);
        free(packets[p].yrngs);
      }

    free(packets);
    free(threads);
  }

  //  Filter local chains by alignment identity
  
  { int64 i, naln, tlens, nalign, nchain, totalLen, diffCutLen;
    ALIGN *aln;
    double tdiffs, meanDiff, diffCut;
    DBLOrder *csort;
    
    csort = Malloc(sizeof(DBLOrder)*NALIGN, "Allocating sorting array");
    if (csort == NULL)
      exit (1);

    // determine identity cutoff
    naln = nchain = totalLen = 0;
    meanDiff = .0;
    for (i = 0; i < NALIGN; i++) 
    { aln = ALIGNS + i;
      if (!aln->top) continue;
      while (aln) 
        { totalLen += aln->mlen;
          meanDiff += aln->sdiff * aln->mlen;
          csort[naln].which = aln - ALIGNS;
          csort[naln].event = aln->sdiff;
          naln++;
          aln = aln->next;
        }
      nchain++;
    }
    if (totalLen > 0)
      meanDiff /= totalLen;
    fprintf(stderr,"%s: retained %lld alignments in %lld local chains\n",Prog_Name,naln,nchain);
    fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,totalLen/2);
    fprintf(stderr,"%s:     mean diffs: %.3f%%\n",Prog_Name,meanDiff*100.0);
    
    // sort by identity descending
    qsort(csort, naln, sizeof(DBLOrder), dblDescOrder);
    // determine cutoff
    if (VERBOSE)
      { int64 k, targetLen, cumLen;
        fprintf(stderr,"%s: alignment diffs summary:\n",Prog_Name);
        fprintf(stderr,"%s:     %12s %12s\n",Prog_Name,"Identity[%]","CumFrac[%]");
        k = 1;
        targetLen = (int64) (1.0 * (k++) / 20.0 * totalLen + .499);
        cumLen = 0;
        for (i = 0; i < naln; i++)
          { aln = ALIGNS + csort[i].which;
            cumLen += aln->mlen;
            if (cumLen >= targetLen)
              { fprintf(stderr,"%s:    %12.3f %12.3f\n",Prog_Name,
                  csort[i].event * 100.0,
                  1.0 * cumLen / totalLen * 100.0);
                targetLen = (int64) (1.0 * (k++) / 20.0 * totalLen + .499);
              }
          }
      }
    diffCutLen = (int64) (alnFracCut * totalLen + .499);
    diffCut = 1.0;
    if (alnFracCut > 0.)
    for (i = 0; i < naln; i++)
      { aln = ALIGNS + csort[i].which;
        diffCutLen -= aln->mlen;
        if (diffCutLen <= 0)
          { diffCut = csort[i].event;
            break;
          }
      }
    if (diffCut < meanDiff)
      diffCut = 1.0;

    // filter alignments below identity cutoff
    nalign = nchain = totalLen = 0;
    for (i = 0; i < NALIGN; i++)
      { aln = ALIGNS + i;
        if (!aln->top) continue;
        naln   = 0;
        tlens  = 0;
        tdiffs = .0;
        while (aln)
          { tlens  += aln->mlen;
            tdiffs += aln->sdiff * aln->mlen;
            naln++;
            aln = aln->next;
          }
        if (tdiffs / tlens <= diffCut)
          continue;
        ALIGNS[i].top = 0;
        totalLen += tlens;
        nalign += naln;
        nchain++;
      }
    
    free(csort);

    fprintf(stderr,"%s: filtered %lld alignments in %lld local chains\n",Prog_Name,nalign,nchain);
    fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,totalLen/2);
    fprintf(stderr,"%s:     diff thres: %.3f%%\n",Prog_Name,diffCut*100.0);
  }

  //  Global one-to-one chaining
  if (globalOne) 
    { int64 i, j, n, blen, blen3, npair, narng, nxrng, nyrng;
      int64 acnt, asize, xsize, ysize, fsize, rsize;
      int64 nchain, nalign, totalLen;
      double mpos, meanDiff;
      ALIGN *alns, *aln;
      RANGE *arngs, *xrngs, *yrngs;
      ScafPair *pairs, *pair;
      ARRAY(ALIGN *) _rejHeads, *rejHeads = &_rejHeads;

      ARRAY_INIT(rejHeads);

      pairs = Malloc(sizeof(ScafPair)*INDEX->n,"Scaffold pairs");
      arngs = Malloc(sizeof(RANGE)*ALNMAX,"A range array");
      xrngs = Malloc(sizeof(RANGE)*ALNMAX,"X range array");
      yrngs = Malloc(sizeof(RANGE)*ALNMAX,"Y range array");
      if (arngs == NULL || xrngs == NULL || yrngs == NULL || pairs == NULL)
        exit (1);

      npair = 0;
      for (i = 0, n = INDEX->n; i < n; i++)
        { alns = ALIGNS + (INDEX->a[i] >> 32);
          acnt = (uint32) INDEX->a[i];
          if (!acnt) continue;
          narng = nxrng = nyrng = 0;
          for (j = 0; j < acnt; j++)
            { aln = alns + j;
              if (!aln->top) continue;
              while (aln) {
                if (aln->rev)
                  { yrngs[nyrng].beg = aln->bbpos;
                    yrngs[nyrng].end = aln->bepos;
                    nyrng++;
                  }
                else
                  { xrngs[nxrng].beg = aln->bbpos;
                    xrngs[nxrng].end = aln->bepos;
                    nxrng++;
                  }
                arngs[narng].beg = aln->abpos;
                arngs[narng].end = aln->aepos;
                narng++;
                aln = aln->next;
              }
            }
          narng = mergeRanges(arngs, narng, UNSORTED);
          nxrng = mergeRanges(xrngs, nxrng, UNSORTED);
          nyrng = mergeRanges(yrngs, nyrng, UNSORTED);
          if (narng == 0)
            continue;
          asize = rangeSetSize(arngs, narng);
          xsize = rangeSetSize(xrngs, nxrng);
          ysize = rangeSetSize(yrngs, nyrng);

          pair = pairs + npair++;
          pair->index = INDEX->a[i];
          pair->aread = alns->aread;
          pair->bread = alns->bread;
          pair->top   = 1;
          
          if (ysize * 2 < xsize)
            pair->rev = 0;
          else if (xsize * 2 < ysize)
            pair->rev = 1;
          else
            { // determine by 'two ends of sequence'
              blen = BSCAFFS[alns->bread].slen;
              fsize = rsize = 0;
              blen3 = blen / 3;
              for (j = 0; j < nxrng; j++)
                { if (xrngs[j].beg > blen3)
                    break;
                  fsize += (xrngs[j].end < blen3? xrngs[j].end : blen3) - xrngs[j].beg;
                }
              for (j = 0; j < nyrng; j++)
                { if (yrngs[j].beg > blen3)
                    break;
                  rsize += (yrngs[j].end < blen3? yrngs[j].end : blen3) - yrngs[j].beg;
                }
              blen3 = blen - blen3;
              for (j = nxrng - 1; j >= 0; j--)
                { if (xrngs[j].end < blen3)
                    break;
                  fsize += xrngs[j].end - (xrngs[j].beg > blen3? xrngs[j].beg : blen3);
                }
              for (j = nyrng - 1; j >= 0; j--)
                { if (yrngs[j].end < blen3)
                    break;
                  rsize += yrngs[j].end - (yrngs[j].beg > blen3? yrngs[j].beg : blen3);
                }
              if (rsize * 2 < fsize)
                pair->rev = 0;
              else if (fsize * 2 < rsize)
                pair->rev = 1;
              else
                pair->rev = xsize < ysize; // fallback to size comparison
            }

          // merge forward and reverse ranges
          nxrng = mergeSortedRangeFuzzy(xrngs, nxrng, yrngs, nyrng, 0, NULL);

          // compute mapping position
          mpos = 0;
          for (j = 0; j < narng; j++)
            mpos += ((double) arngs[j].beg + arngs[j].end) * ((double) arngs[j].end - arngs[j].beg);
          mpos /= asize;
          
          xsize = rangeSetSize(xrngs, nxrng);
          pair->size = xsize;
          pair->span = xrngs[nxrng-1].end - xrngs[0].beg;
          pair->mpos = mpos;
          
          pair->mlen = asize + xsize;

          pair->narng = narng;
          pair->nbrng = nxrng;

          pair->arngs = Malloc(sizeof(RANGE)*narng,"A ranges in scaffold pair");
          pair->brngs = Malloc(sizeof(RANGE)*nxrng,"B ranges in scaffold pair");
          if (pair->arngs == NULL || pair->brngs == NULL)
            exit (1);
          memcpy(pair->arngs, arngs, sizeof(RANGE)*narng);
          memcpy(pair->brngs, xrngs, sizeof(RANGE)*nxrng);
        }

      // global selection of mapping pairs
      { int n1, n2;
        int64 la, lb, ca, cb;
        uint32 na, nb;
        // init range arrays for each sequence
        typedef ARRAY(RANGE) Range_Array;
        Range_Array *arrayA, *arrayB, *arrA, *arrB;
        Range_Array _aRay, *aRay = &_aRay;
        Range_Array _bRay, *bRay = &_bRay;
        arrayA = Malloc(sizeof(Range_Array)*NASCAFF,"Range arrays A");
        arrayB = Malloc(sizeof(Range_Array)*NBSCAFF,"Range arrays B");
        if (arrayA == NULL || arrayB == NULL)
          exit (1);
        for (i = 0; i < NASCAFF; i++)
          ARRAY_INIT(arrayA+i);
        for (i = 0; i < NBSCAFF; i++)
          ARRAY_INIT(arrayB+i);
        // select non-overlapping pairs
        ARRAY_INIT(aRay);
        ARRAY_INIT(bRay);
        // sort scaffold pairs by matching size descending
        qsort(pairs, npair, sizeof(ScafPair), scafPairSOrder);
        for (i = 0; i < npair; i++)
          { pair = pairs + i;
            // check A side
            arrA = arrayA + pair->aread;
            n1 = arrA->n;
            n2 = pair->narng;
            na = n1 + n2;
            ARRAY_CLEAR(aRay);
            ARRAY_RESIZE(RANGE, aRay, na);
            memcpy(aRay->a, arrA->a, sizeof(RANGE) * n1);
            la = rangeSetSize(pair->arngs, n2);
            na = mergeSortedRangeFuzzy(aRay->a, n1, pair->arngs, n2, minGapFill, &ca);
            // check B side
            arrB = arrayB + pair->bread;
            n1 = arrB->n;
            n2 = pair->nbrng;
            nb = n1 + n2;
            ARRAY_CLEAR(bRay);
            ARRAY_RESIZE(RANGE, bRay, nb);
            memcpy(bRay->a, arrB->a, sizeof(RANGE) * n1);
            lb = rangeSetSize(pair->brngs, n2);
            nb = mergeSortedRangeFuzzy(bRay->a, n1, pair->brngs, n2, minGapFill, &cb);
            // decide to select or not
            // filter if [either or both?] exceeds maxOverlap
            if (ca > la * maxGlobOvl || cb > lb * maxGlobOvl)
              pair->top = 0;
            else
              { ARRAY_RESIZE(RANGE, arrA, na);
                memcpy(arrA->a, aRay->a, sizeof(RANGE) * na);
                arrA->n = na;
                ARRAY_RESIZE(RANGE, arrB, nb);
                memcpy(arrB->a, bRay->a, sizeof(RANGE) * nb);
                arrB->n = nb;
              }
          }

        nchain = nalign = totalLen = 0;
        meanDiff = .0;
        n1 = 0;
        for (i = 0; i < npair; i++)
          { pair = pairs + i;
            if (pair->top) {
              if (n1 < i) // compact pairs array
                pairs[n1] = *pair;
              n1++;
              continue;
            }
            // clear alignments non-selected pairs
            alns = ALIGNS + (pair->index >> 32);
            acnt = (uint32) pair->index;
            for (j = 0; j < acnt; j++)
              { aln = alns + j;
                if (aln->top)
                  { ARRAY_PUSH(ALIGN *, rejHeads, aln);
                    aln->top = 0;
                    while (aln)
                      { totalLen += aln->mlen;
                        meanDiff += aln->sdiff * aln->mlen;
                        nalign++;
                        aln = aln->next;
                      }
                    nchain++;
                  }
              }
            free(pair->arngs);
            free(pair->brngs);
          }
        if (totalLen > 0)
          meanDiff /= totalLen;
        npair = n1;

        // destroy range arrays
        ARRAY_FREE(aRay);
        ARRAY_FREE(bRay);
        for (i = 0; i < NASCAFF; i++)
          ARRAY_FREE(arrayA+i);
        for (i = 0; i < NBSCAFF; i++)
          ARRAY_FREE(arrayB+i);
        free(arrayA);
        free(arrayB);

        fprintf(stderr,"%s: filtered %lld alignments in %lld global chains\n",Prog_Name,nalign,nchain);
        fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,totalLen/2);
        fprintf(stderr,"%s:     mean diffs: %.3f%%\n",Prog_Name,meanDiff*100.0);
      }

      // sort query scaffolds by mapping positions on reference
      if (sortQuery && npair)
        { int k, aread, bread, n1;
          ScafPair *scafs, *scaf;
          FILE *out;
          if (sFileOut != NULL)
            out = fopen(sFileOut,"w");
          else
            out = stdout;
          if (out == NULL)
            { fprintf(stderr,"%s: cannot open sorted query file %s\n",Prog_Name, sFileOut);
              exit (1);
            }
          // sort scaffold pairs by B and then size descending
          qsort(pairs, npair, sizeof(ScafPair), scafPairBOrder);

          bread = pairs[0].bread;
          blen  = BSCAFFS[bread].slen;
          for (i = 1, j = 0; i <= npair; i++)
            { if (i == npair || pairs[i].bread != bread)
                { // new scaffold
                  if (pairs[j].size < minAlnFrac * blen ||
                      pairs[j].span < minSpnFrac * blen ||
                      (i > j + 1 && pairs[j].size * minCfScore < pairs[j+1].size))
                      // bread cannot be confidently placed
                      pairs[j].top = 0; // also remove j-th pair
                  for (k = j + 1; k < i; k++)
                    pairs[k].top = 0;
                  j = i;
                  if (j < npair)
                    { bread = pairs[j].bread; 
                      blen  = BSCAFFS[bread].slen;
                    }
                }
            }
          
          nchain = nalign = totalLen = 0;
          meanDiff = .0;
          n1 = 0;
          for (i = 0; i < npair; i++)
            { pair = pairs + i;
              if (pair->top) {
                if (n1 < i) // compact pairs array
                  pairs[n1] = *pair;
                n1++;
                continue;
              }
              // clear alignments non-selected pairs
              alns = ALIGNS + (pair->index >> 32);
              acnt = (uint32) pair->index;
              for (j = 0; j < acnt; j++)
                { aln = alns + j;
                  if (aln->top)
                    { aln->top = 0;
                      while (aln)
                        { totalLen += aln->mlen;
                          meanDiff += aln->sdiff * aln->mlen;
                          nalign++;
                          aln = aln->next;
                        }
                      nchain++;
                    }
                }
              free(pair->arngs);
              free(pair->brngs);
            }
          if (totalLen > 0)
            meanDiff /= totalLen;
          npair = n1;
          
          if (npair)
            { // collect sorted scaffolds
              scafs = Malloc(sizeof(ScafPair)*npair,"Sorted scaffold pairs");
              if (scafs == NULL)
                exit (1);
              for (i = 0; i < npair; i++)
                { pair = pairs + i;
                  scaf = scafs + i;
                  *scaf = *pair;
                  scaf->index = aRefIdx[scaf->aread]? 
                    ((uint64) aRefIdx[scaf->aread]) << 32 | scaf->aread : 
                    ((uint64) NASCAFF + 1) << 32 | scaf->aread;
                }
              qsort(scafs, npair, sizeof(ScafPair), scafPairAOrder);
              
              // ordered reference and query scaffolds
              aread = scafs->aread;
              fprintf(out,"R\t%s\t+\tNA\n", AHEADER + ASCAFFS[aread].hoff);
              for (i = 0; i < npair; i++)
                { scaf = scafs + i;
                  if (scaf->aread != aread)
                    { aread = scaf->aread;
                      fprintf(out,"R\t%s\t+\tNA\n", AHEADER + ASCAFFS[aread].hoff);
                    }
                }
              memset(bRefIdx, 0, sizeof(int)*NBSCAFF);
              bread = scafs->bread;
              fprintf(out,"Q\t%s\t%c\t%s\n", BHEADER + BSCAFFS[bread].hoff, scafs->rev? '-' : '+', 
                AHEADER + ASCAFFS[scafs->aread].hoff);
              bRefIdx[bread] = 1;
              for (i = 0; i < npair; i++)
                { scaf = scafs + i;
                  if (scaf->bread != bread)
                    { bread = scaf->bread;
                      fprintf(out,"Q\t%s\t%c\t%s\n", BHEADER + BSCAFFS[bread].hoff, scaf->rev? '-' : '+', 
                        AHEADER + ASCAFFS[scaf->aread].hoff);
                      bRefIdx[bread] = 1;
                    }
                }
              for (i = 0; i < NBSCAFF; i++)
                if (!bRefIdx[i])
                  fprintf(out,"Q\t%s\t+\tNA\n", BHEADER + BSCAFFS[i].hoff);

              free(scafs);
            }

          if (out != stdout)
            fclose(out);
          else
            fflush(out);
          
          fprintf(stderr,"%s: filtered %lld alignments in %lld chains\n",Prog_Name,nalign,nchain);
          fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,totalLen/2);
          fprintf(stderr,"%s:     mean diffs: %.3f%%\n",Prog_Name,meanDiff*100.0);
        }
      
      // 1. rescue chains of unselected pairs on still unassigned sequence (not with -S)
      if (npair > 0 && minRescue > 0 && !sortQuery)
        { RangeSet *setA, *setB;
          int64     nres, bres;
          double    keptDiff;

          setA = newRangeSets(NASCAFF);
          setB = newRangeSets(NBSCAFF);
          keptDiff = addKeptCoverage(pairs, npair, setA, setB);
          nres = chainRescue(rejHeads->a, (int64) rejHeads->n, setA, setB, minRescue,
                             maxDivRatio * keptDiff, &bres);
          fprintf(stderr,"%s: rescued %lld chains from unselected pairs\n",Prog_Name,nres);
          fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,bres);
          freeRangeSets(setA, NASCAFF);
          freeRangeSets(setB, NBSCAFF);
        }

      // 2. alignment-level exclusivity: drop redundant copies
      if (exclFrac > 0.)
        { int64 nd, bd;

          nd = exclusiveFilter(exclFrac, &bd);
          fprintf(stderr,"%s: exclusivity dropped %lld alignments\n",Prog_Name,nd);
          fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,bd);
        }

      // 3. gap-fill collinear, unassigned alignments in selected pairs
      if (npair > 0 && gapFilling)
        { RangeSet *setA, *setB;
          int64     nres, bres;

          setA = newRangeSets(NASCAFF);
          setB = newRangeSets(NBSCAFF);
          addAllKeptCoverage(setA, setB);
          nres = gapFill(pairs, npair, setA, setB, &bres);
          fprintf(stderr,"%s: gap-filled %lld alignments\n",Prog_Name,nres);
          fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,bres);
          freeRangeSets(setA, NASCAFF);
          freeRangeSets(setB, NBSCAFF);
        }
      ARRAY_FREE(rejHeads);

      // free pairs
      for (i = 0; i < npair; i++)
        { pair = pairs + i;
          free(pair->arngs);
          free(pair->brngs);
        }
      free(pairs);
      free(arngs);
      free(xrngs);
      free(yrngs);
    }

  //  Write out chains: each chain is an 'a' group of its alignments in A order,
  //    with a 'p' line (A gap, B gap; negative = overlap) between consecutive members.
  //    Chains are ordered by A scaffold, A start, B scaffold.

  { int64     i, k, n, nchain, nalign, totalLen, maxlen, adel, bdel;
    double    meanDiff;
    ALIGN    *aln, **mem;
    ChainRef *chains;
    RangeSet *covUA, *covDA, *covUB, *covDB;

    nchain = 0;
    maxlen = 1;
    for (i = 0; i < NALIGN; i++)
      if (ALIGNS[i].top)
        { for (n = 0, aln = ALIGNS + i; aln != NULL; aln = aln->next)
            n += 1;
          if (n > maxlen)
            maxlen = n;
          nchain += 1;
        }

    chains = (ChainRef *) Malloc(sizeof(ChainRef) * (nchain > 0 ? nchain : 1), "Chain list");
    mem    = (ALIGN **) Malloc(sizeof(ALIGN *) * maxlen, "Chain members");
    if (chains == NULL || mem == NULL)
      exit (1);

    k = 0;
    for (i = 0; i < NALIGN; i++)
      if (ALIGNS[i].top)
        { chains[k].head = ALIGNS + i;
          chains[k].abeg = ALIGNS[i].abpos;
          for (aln = ALIGNS + i; aln != NULL; aln = aln->next)
            if (aln->abpos < chains[k].abeg)
              chains[k].abeg = aln->abpos;
          k += 1;
        }
    qsort(chains, nchain, sizeof(ChainRef), chainRefOrder);

    covUA = newRangeSets(NASCAFF);
    covDA = newRangeSets(NASCAFF);
    covUB = newRangeSets(NBSCAFF);
    covDB = newRangeSets(NBSCAFF);

    nalign   = totalLen = 0;
    meanDiff = .0;
    for (i = 0; i < nchain; i++)
      { for (n = 0, aln = chains[i].head; aln != NULL; aln = aln->next)
          mem[n++] = aln;
        qsort(mem, n, sizeof(ALIGN *), alnPtrAOrder);

        oneWriteLine(output,'a',0,0);
        for (k = 0; k < n; k++)
          { aln = mem[k];
            if (k > 0)
              { adel = aln->abpos - mem[k-1]->aepos;
                if (aln->rev)
                  bdel = mem[k-1]->bbpos - aln->bepos;
                else
                  bdel = aln->bbpos - mem[k-1]->bepos;
                oneInt(output,0) = adel;
                oneInt(output,1) = bdel;
                oneWriteLine(output,'p',0,0);
              }
            copyAlignment(input, output, aln->which);
            coverageAdd(covUA + aln->aread, covDA + aln->aread, aln->abpos, aln->aepos);
            coverageAdd(covUB + aln->bread, covDB + aln->bread, aln->bbpos, aln->bepos);
            totalLen += aln->mlen;
            meanDiff += aln->sdiff * aln->mlen;
            nalign   += 1;
          }
      }
    if (totalLen > 0)
      meanDiff /= totalLen;

    free(chains);
    free(mem);

    fprintf(stderr,"%s: retained %lld alignments in %lld chains\n",Prog_Name,nalign,nchain);
    fprintf(stderr,"%s:     total size: %lld\n",Prog_Name,totalLen/2);
    fprintf(stderr,"%s:     mean diffs: %.3f%%\n",Prog_Name,meanDiff*100.0);

    printCoverage("A", covUA, covDA, NASCAFF, acgtA);
    printCoverage("B", covUB, covDB, NBSCAFF, acgtB);
    freeRangeSets(covUA, NASCAFF);
    freeRangeSets(covDA, NASCAFF);
    freeRangeSets(covUB, NBSCAFF);
    freeRangeSets(covDB, NBSCAFF);
  }

  oneFileClose(input);
  oneFileClose(output);
  
  free(ALIGNS);
  free(aRefIdx);
  free(bRefIdx);
  ARRAY_FREE(INDEX);

  Close_GDB(AGDB);
  if (ISTWO)
    Close_GDB(BGDB);

  free(CommandLine);
  free(Command_Line);
  free(Prog_Name);

  Catenate(NULL,NULL,NULL,NULL);

  exit (0);
}
