#ifndef _macros_h
#define _macros_h

/* Load-time macros for .ode and .ani files.

     #define N=50, M=N/2        define (several per line; may use earlier ones)
     -D N=80  -D M=20           same from the command line; these win over
                                a #define of the same name in the file
     $N   $(N*N-1)   $(1/N)     substituted before the line is parsed

   A bare $name is replaced only if name is a defined macro, so ani colors
   such as $red are left alone.  $(expr) is always evaluated.  Arithmetic is
   done in double precision and printed with %.15g, so integral results look
   like integers (2499) and others like decimals (0.02).
*/

/* Process one logical line in place.  buf holds the line and has room for
   cap bytes.  A "#define" line is recorded (and left as a comment);
   any other non-comment line has its $ forms expanded.
   Returns 0 on success, -1 on error (a message has been printed and the
   line is left unchanged). */
int macro_process_line(char *buf, int cap);

/* Handle the argument of -D, e.g. "N=200" or "N=200,M=5". Returns 0 or -1. */
int macro_define_cmdline(const char *arg);

/* Forget macros defined in a model file (those from -D are kept).  Called
   when a new .ode file is about to be read. */
void macro_reset_file_defs(void);

/* Nonzero: print each line that changes under expansion. */
void macro_set_echo(int on);

#endif
