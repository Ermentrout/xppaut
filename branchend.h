#ifndef _branchend_h_
#define _branchend_h_

/* The end of a branch of periodic orbits whose period is still growing: is it heading for a saddle-node on an
   invariant circle (SNIC) or for a homoclinic orbit?  See branchend.c. */

/* Look at the end of every branch of periodic orbits in the diagram.  New findings are announced, added to the table of
   codim-2 points and marked on the diagram.  Returns the number of new ones. */
int classify_cycle_ends(void);

/* the note to write next to the point with this label on the diagram ("SNIC", "SNIC?" or "HOM?"), or NULL */
const char *branch_end_note(int lab);

void branch_end_clear(void);

#endif
