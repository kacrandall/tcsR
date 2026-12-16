package javax.swing;
import java.awt.Component;
/** Headless stand-in for TCS 1.21's message dialogs: prints them to stderr. */
public class JOptionPane extends JComponent {
  public static final int ERROR_MESSAGE=0, INFORMATION_MESSAGE=1, WARNING_MESSAGE=2, QUESTION_MESSAGE=3, PLAIN_MESSAGE=-1;
  public static final int YES_OPTION=0, NO_OPTION=1, CANCEL_OPTION=2, OK_OPTION=0, CLOSED_OPTION=-1;
  public static final int DEFAULT_OPTION=-1, YES_NO_OPTION=0, YES_NO_CANCEL_OPTION=1, OK_CANCEL_OPTION=2;
  public static final Object UNINITIALIZED_VALUE="uninitializedValue";
  static void say(Object title,Object msg){System.err.println("[TCS dialog] "+title+": "+String.valueOf(msg).replace('\n',' '));}
  public static void showMessageDialog(Component p,Object m){say("message",m);}
  public static void showMessageDialog(Component p,Object m,String t,int type){say(t,m);}
  public static void showMessageDialog(Component p,Object m,String t,int type,Icon i){say(t,m);}
  public static int showConfirmDialog(Component p,Object m){say("confirm",m);return YES_OPTION;}
  public static int showConfirmDialog(Component p,Object m,String t,int o){say(t,m);return YES_OPTION;}
  public static int showConfirmDialog(Component p,Object m,String t,int o,int type){say(t,m);return YES_OPTION;}
  public static String showInputDialog(Object m){say("input",m);return null;}
  public static String showInputDialog(Component p,Object m){say("input",m);return null;}
  public static int showOptionDialog(Component p,Object m,String t,int o,int type,Icon i,Object[] opts,Object init){say(t,m);return 0;}
}
