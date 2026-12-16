import java.lang.reflect.*;
/** Run TCS 1.21 (clad.TCS.runTCS) without its GUI.
 *  args: input(.phy|.nex) out.graph gapsFifth(true|false) maxSteps(0 = TCS's own 95% limit) out.log */
public class RunTCS{public static void main(String[] a)throws Exception{
  clad.TCS t=new clad.TCS();
  Field f=clad.TCS.class.getDeclaredField("Log");f.setAccessible(true);
  if(f.get(t)==null)f.set(t,new clad.Logger());
  int max=Integer.parseInt(a[3]);
  if(max>0){t.setMaxDistance(max);Field c=clad.TCS.class.getDeclaredField("commandLineMax");c.setAccessible(true);c.setBoolean(t,true);}
  boolean ok=t.runTCS(a[0],a[1],Boolean.parseBoolean(a[2]),false,a[4]);
  System.out.println("ok="+ok);System.exit(0);}}
