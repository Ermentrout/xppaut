/* macros.c -- load-time macros ($N, $(N*N-1), #define, -D) for .ode/.ani files.
   See macros.h.  Self-contained: only needs plintf() from ggets.c. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include "macros.h"

int plintf(char *fmt,...);

#define MAXMACROS 128
#define MACNAME 48
#define WORKLEN 4096

typedef struct {
  char name[MACNAME];
  double val;
  int fromcmd;       /* set by -D: not overridden by a #define in the file */
} MACRO;

static MACRO mtab[MAXMACROS];
static int nmac=0;
static int echo_on=0;

/* names that a macro may not take: the ani color names ($red etc.) and the
   evaluator's own functions/constants */
static const char *colors[]={
  "WHITE","RED","REDORANGE","ORANGE","YELLOWORANGE","YELLOW","YELLOWGREEN",
  "GREEN","BLUEGREEN","BLUE","PURPLE","BLACK",NULL};
static const char *reserved[]={
  "FLOOR","CEIL","INT","ROUND","SQRT","ABS","MIN","MAX","PI",NULL};

void macro_set_echo(int on){echo_on=on;}

/* forget macros defined in a model file, keep those given with -D */
void macro_reset_file_defs(void)
{
  int i,j=0;
  for(i=0;i<nmac;i++)
    if(mtab[i].fromcmd){if(i!=j)mtab[j]=mtab[i];j++;}
  nmac=j;
}

static int in_list(const char **list,const char *name,int len)
{
  char up[MACNAME];
  int i;
  if(len>=MACNAME)return 0;
  for(i=0;i<len;i++)up[i]=(char)toupper((unsigned char)name[i]);
  up[len]=0;
  for(i=0;list[i];i++)if(strcmp(up,list[i])==0)return 1;
  return 0;
}
static int is_color(const char *name,int len){return in_list(colors,name,len);}
static int is_reserved(const char *name)
{
  int len=(int)strlen(name);
  return in_list(colors,name,len)||in_list(reserved,name,len);
}

static int find_macro(const char *name,int len)
{
  int i;
  for(i=0;i<nmac;i++)
    if((int)strlen(mtab[i].name)==len&&strncmp(mtab[i].name,name,len)==0)return i;
  return -1;
}

static int ident_start(int c){return isalpha(c)||c=='_';}
static int ident_char(int c){return isalnum(c)||c=='_';}

/* ---------------- expression evaluator (double precision) ---------------- */

typedef struct {
  const char *p;
  int err;
  char msg[160];
} PARSER;

static void perr(PARSER *ps,const char *m)
{
  if(!ps->err){ps->err=1;snprintf(ps->msg,sizeof(ps->msg),"%s",m);}
}

static void skipws(PARSER *ps){while(*ps->p&&isspace((unsigned char)*ps->p))ps->p++;}

static double parse_expr(PARSER *ps);

static double call_function(PARSER *ps,const char *name,double *a,int na)
{
  if(strcmp(name,"floor")==0&&na==1)return floor(a[0]);
  if(strcmp(name,"ceil")==0&&na==1)return ceil(a[0]);
  if(strcmp(name,"int")==0&&na==1)return trunc(a[0]);
  if(strcmp(name,"round")==0&&na==1)return floor(a[0]+0.5);
  if(strcmp(name,"abs")==0&&na==1)return fabs(a[0]);
  if(strcmp(name,"sqrt")==0&&na==1){
    if(a[0]<0){perr(ps,"sqrt of a negative number");return 0;}
    return sqrt(a[0]);
  }
  if(strcmp(name,"min")==0&&na==2)return a[0]<a[1]?a[0]:a[1];
  if(strcmp(name,"max")==0&&na==2)return a[0]>a[1]?a[0]:a[1];
  perr(ps,"unknown function or wrong number of arguments");
  return 0;
}

static double parse_atom(PARSER *ps)
{
  double v=0;
  skipws(ps);
  if(*ps->p=='$')ps->p++;           /* allow $N inside an expression */
  if(*ps->p=='('){
    ps->p++;
    v=parse_expr(ps);
    skipws(ps);
    if(*ps->p!=')'){perr(ps,"missing )");return 0;}
    ps->p++;
    return v;
  }
  if(isdigit((unsigned char)*ps->p)||*ps->p=='.'){
    char *end;
    v=strtod(ps->p,&end);
    if(end==ps->p){perr(ps,"bad number");return 0;}
    ps->p=end;
    return v;
  }
  if(ident_start((unsigned char)*ps->p)){
    char name[MACNAME];
    int n=0,k;
    while(ident_char((unsigned char)ps->p[n])){
      if(n<MACNAME-1)name[n]=ps->p[n];
      n++;
    }
    if(n>=MACNAME){perr(ps,"name too long");return 0;}
    name[n]=0;
    ps->p+=n;
    skipws(ps);
    if(*ps->p=='('){                 /* function call */
      double a[2];
      int na=0;
      ps->p++;
      skipws(ps);
      if(*ps->p!=')'){
        while(1){
          double x=parse_expr(ps);
          if(ps->err)return 0;
          if(na<2)a[na]=x;
          na++;
          skipws(ps);
          if(*ps->p==','){ps->p++;continue;}
          break;
        }
      }
      if(*ps->p!=')'){perr(ps,"missing ) after function arguments");return 0;}
      ps->p++;
      if(na>2){perr(ps,"too many function arguments");return 0;}
      return call_function(ps,name,a,na);
    }
    k=find_macro(name,n);
    if(k>=0)return mtab[k].val;
    if(strcmp(name,"pi")==0)return 3.14159265358979323846;
    {
      char m[160];
      snprintf(m,sizeof(m),"undefined macro '%s'",name);
      perr(ps,m);
    }
    return 0;
  }
  perr(ps,"unexpected character in expression");
  return 0;
}

static double parse_unary(PARSER *ps);

static double parse_power(PARSER *ps)
{
  double b=parse_atom(ps);
  skipws(ps);
  if(!ps->err&&*ps->p=='^'){
    double e;
    ps->p++;
    e=parse_unary(ps);               /* right associative */
    return pow(b,e);
  }
  return b;
}

static double parse_unary(PARSER *ps)
{
  skipws(ps);
  if(*ps->p=='-'){ps->p++;return -parse_unary(ps);}
  if(*ps->p=='+'){ps->p++;return parse_unary(ps);}
  return parse_power(ps);
}

static double parse_term(PARSER *ps)
{
  double v=parse_unary(ps);
  while(!ps->err){
    skipws(ps);
    if(*ps->p=='*'){ps->p++;v*=parse_unary(ps);}
    else if(*ps->p=='/'){
      double d;
      ps->p++;
      d=parse_unary(ps);
      if(d==0){perr(ps,"division by zero");return 0;}
      v/=d;
    }
    else if(*ps->p=='%'){
      double d;
      ps->p++;
      d=parse_unary(ps);
      if(d==0){perr(ps,"modulus by zero");return 0;}
      v=fmod(v,d);
    }
    else break;
  }
  return v;
}

static double parse_expr(PARSER *ps)
{
  double v=parse_term(ps);
  while(!ps->err){
    skipws(ps);
    if(*ps->p=='+'){ps->p++;v+=parse_term(ps);}
    else if(*ps->p=='-'){ps->p++;v-=parse_term(ps);}
    else break;
  }
  return v;
}

static int evaluate_text(const char *text,double *val,char *msg,int msglen)
{
  PARSER ps;
  double v;
  ps.p=text;ps.err=0;ps.msg[0]=0;
  v=parse_expr(&ps);
  skipws(&ps);
  if(!ps.err&&*ps.p)perr(&ps,"unexpected text after expression");
  if(ps.err){snprintf(msg,msglen,"%s",ps.msg);return -1;}
  *val=v;
  return 0;
}

static void format_value(double v,char *out,int n)
{
  if(v==0)v=0.0;                     /* no "-0" */
  snprintf(out,n,"%.15g",v);
}

/* ---------------- expansion of $ forms in a line ---------------- */

/* Expand into out (size cap).  Returns 0 or -1. */
static int expand(const char *in,char *out,int cap)
{
  int o=0;
  const char *p=in;
  char msg[160],num[40];
  while(*p){
    if(*p=='$'&&p[1]=='('){
      const char *q=p+2;
      int depth=1,len;
      char expr[WORKLEN];
      double v;
      while(*q&&depth>0){
        if(*q=='(')depth++;
        else if(*q==')')depth--;
        q++;
      }
      if(depth!=0){
        plintf("Macro error: unbalanced parentheses in $( ... ) in: %s\n",in);
        return -1;
      }
      len=(int)(q-(p+2))-1;          /* text between the parentheses */
      if(len>=WORKLEN){plintf("Macro error: expression too long\n");return -1;}
      memcpy(expr,p+2,len);expr[len]=0;
      if(evaluate_text(expr,&v,msg,sizeof(msg))<0){
        plintf("Macro error in $(%s): %s\n",expr,msg);
        return -1;
      }
      format_value(v,num,sizeof(num));
      len=(int)strlen(num);
      if(o+len>=cap){plintf("Macro error: line too long after expansion\n");return -1;}
      memcpy(out+o,num,len);o+=len;
      p=q;
      continue;
    }
    if(*p=='$'&&ident_start((unsigned char)p[1])){
      int n=0,k;
      while(ident_char((unsigned char)p[1+n]))n++;
      k=find_macro(p+1,n);
      if(k>=0){
        int len;
        format_value(mtab[k].val,num,sizeof(num));
        len=(int)strlen(num);
        if(o+len>=cap){plintf("Macro error: line too long after expansion\n");return -1;}
        memcpy(out+o,num,len);o+=len;
        p+=1+n;
        continue;
      }
      /* not a macro: leave it alone (ani colors like $red are expected);
         anything else is probably a typo, so say so */
      if(!is_color(p+1,n)){
        char nm[MACNAME];
        int m=n<MACNAME-1?n:MACNAME-1;
        memcpy(nm,p+1,m);nm[m]=0;
        plintf("Macro warning: $%s is not a defined macro; left as is\n",nm);
      }
    }
    if(o+1>=cap){plintf("Macro error: line too long after expansion\n");return -1;}
    out[o++]=*p++;
  }
  out[o]=0;
  return 0;
}

/* ---------------- definitions ---------------- */

static void trim(char *s)
{
  int n=(int)strlen(s),i=0;
  while(n>0&&isspace((unsigned char)s[n-1]))s[--n]=0;
  while(s[i]&&isspace((unsigned char)s[i]))i++;
  if(i>0)memmove(s,s+i,strlen(s+i)+1);
}

static int set_macro(const char *name,double val,int fromcmd)
{
  int k=find_macro(name,(int)strlen(name));
  if(k>=0){
    if(mtab[k].fromcmd&&!fromcmd){
      plintf("Macro %s=%.15g from the command line is kept; ignoring #define\n",
             name,mtab[k].val);
      return 1;
    }
    mtab[k].val=val;mtab[k].fromcmd=fromcmd;
    return 0;
  }
  if(nmac>=MAXMACROS){plintf("Macro error: too many macros (max %d)\n",MAXMACROS);return -1;}
  strcpy(mtab[nmac].name,name);
  mtab[nmac].val=val;
  mtab[nmac].fromcmd=fromcmd;
  nmac++;
  return 0;
}

/* one "name=expr" or "name expr" item */
static int define_item(char *item,int fromcmd)
{
  char name[MACNAME],expanded[WORKLEN],msg[160];
  char *eq,*expr;
  int n,i;
  double v;
  trim(item);
  if(item[0]==0)return 0;
  eq=strchr(item,'=');
  if(eq){*eq=0;expr=eq+1;}
  else {
    expr=item;
    while(*expr&&!isspace((unsigned char)*expr))expr++;
    if(*expr){*expr=0;expr++;}
  }
  trim(item);trim(expr);
  n=(int)strlen(item);
  if(n==0||n>=MACNAME||!ident_start((unsigned char)item[0])){
    plintf("Macro error: bad macro name '%s'\n",item);return -1;
  }
  for(i=0;i<n;i++)if(!ident_char((unsigned char)item[i])){
    plintf("Macro error: bad macro name '%s'\n",item);return -1;
  }
  if(is_reserved(item)){
    plintf("Macro error: '%s' is reserved (color name or function)\n",item);return -1;
  }
  if(expr[0]==0){plintf("Macro error: %s has no value\n",item);return -1;}
  strcpy(name,item);
  if(expand(expr,expanded,sizeof(expanded))<0)return -1;
  if(evaluate_text(expanded,&v,msg,sizeof(msg))<0){
    plintf("Macro error in definition of %s: %s\n",name,msg);return -1;
  }
  i=set_macro(name,v,fromcmd);
  if(i<0)return -1;
  if(i==0)plintf("Macro %s=%.15g\n",name,v);
  return 0;
}

/* split a list on commas at parenthesis depth 0 and define each item */
static int define_list(const char *text,int fromcmd)
{
  char buf[WORKLEN];
  char *start,*c;
  int depth=0,rc=0;
  if(strlen(text)>=sizeof(buf)){plintf("Macro error: definition too long\n");return -1;}
  strcpy(buf,text);
  start=buf;
  for(c=buf;;c++){
    if(*c=='(')depth++;
    else if(*c==')')depth--;
    if((*c==','&&depth==0)||*c==0){
      char save=*c;
      *c=0;
      if(define_item(start,fromcmd)<0)rc=-1;
      if(save==0)break;
      start=c+1;
    }
  }
  return rc;
}

int macro_define_cmdline(const char *arg)
{
  return define_list(arg,1);
}

/* ---------------- entry point ---------------- */

int macro_process_line(char *buf,int cap)
{
  char *p=buf,tmp[WORKLEN];
  if(cap>WORKLEN)cap=WORKLEN;
  while(*p&&isspace((unsigned char)*p))p++;
  if(strncmp(p,"#define",7)==0&&(p[7]==0||isspace((unsigned char)p[7]))){
    char body[WORKLEN],*h;
    if(strlen(p+7)>=sizeof(body))return -1;
    strcpy(body,p+7);
    h=strchr(body,'#');              /* trailing comment */
    if(h)*h=0;
    return define_list(body,0);
  }
  if(*p=='#')return 0;               /* ordinary comment: leave untouched */
  if(strchr(buf,'$')==NULL)return 0; /* fast path: nothing to do */
  if(expand(buf,tmp,cap)<0)return -1;
  if(echo_on&&strcmp(buf,tmp)!=0){
    char a[WORKLEN],b[WORKLEN];
    strcpy(a,buf);trim(a);strcpy(b,tmp);trim(b);
    plintf("macro: %s\n   ->  %s\n",a,b);
  }
  strcpy(buf,tmp);
  return 0;
}
