#ifndef _alleq_h_
#define _alleq_h_

/* Find every equilibrium of a two-variable flow in the current plot window
   and draw it, with (optionally) its unstable and stable manifolds.
   Returns the number found, or a negative number if it cannot be done; in
   that case *why points to a short explanation. */
int all_equilibria_2d(int draw_unstable,int draw_stable,int draw_strong,int draw_strongu,int *nstable,
		      int *nsaddle,int *nunstable,char **why);

/* what the Sing pts "(A)ll" item last used */
extern int AllEqUnstable,AllEqStable,AllEqStrong,AllEqStrongU;

#endif
