#ifndef _codim2ui_h_
#define _codim2ui_h_
#include <X11/Xlib.h>
#include "codim2.h"

/* event handling for the table window (codim2.c) */
void codim2_expose(Window w);
void codim2_enter(Window w,int b);
void codim2_button(XEvent ev);

/* the lines drawn through a selected point in the two-parameter diagram (auto_nox.c) */
void codim2_set_cross(double x,double y,int icp1,int icp2);
void codim2_cross_off(void);
void codim2_draw_cross(void);

#endif
