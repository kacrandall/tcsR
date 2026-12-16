import java.lang.reflect.*;
/** Print TCS 1.21's connection limit (clad.Utils.calcPars, as in TCS.buildParseTable)
 *  for each alignment length given. args: prob L1 [L2 ...] */
public class LimitTCS{public static void main(String[] a)throws Exception{
  Method m=Class.forName("clad.Utils").getDeclaredMethod("calcPars",int.class,int.class,int.class);m.setAccessible(true);
  double p=Double.parseDouble(a[0]);
  for(int k=1;k<a.length;k++){int L=Integer.parseInt(a[k]);int j=0;double v=1;
    while(v>p){v=(Double)m.invoke(null,++j,L-j,2000);}
    System.out.println(L+","+(j-1));}}}
