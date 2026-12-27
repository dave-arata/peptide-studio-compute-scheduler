using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using System.Web.Script.Serialization;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Documents;
using System.Windows.Input;
using System.Windows.Markup;
using System.Windows.Media;
using System.Windows.Media.Imaging;
using System.Windows.Threading;
using System.Runtime.InteropServices;
using System.Windows.Interop;

[assembly: AssemblyTitle("Peptide Studio Compute Scheduler")]
[assembly: AssemblyProduct("Peptide Studio Compute Scheduler")]
[assembly: AssemblyDescription("Molecular simulation queue, controls and analysis for Peptide Studio")]
[assembly: AssemblyVersion("1.1.0.0")]

public class Record {
    public string sourceId {get;set;}
    public string taskType {get;set;}
    public Visibility TypeVisible {get{return String.IsNullOrEmpty(taskType)?Visibility.Collapsed:Visibility.Visible;}}
    public string stamp {get;set;}
    public string title {get;set;}
    public string detail {get;set;}
    public string state {get;set;}
    public string path {get;set;}
    public string Tone {get {return Scheduler.ColorOf(state);}}
    public override string ToString() {return stamp + "  " + title + "  " + state;}
}

public class Job {
    public string id {get;set;}
    public int key {get;set;}
    public string gpu {get;set;}
    public string name {get;set;}
    public string role {get;set;}
    public string state {get;set;}
    public string rate {get;set;}
    public string eta {get;set;}
    public string checkpoint {get;set;}
    public string where {get;set;}
    public string memory {get;set;}
    public string message {get;set;}
    public string folder {get;set;}
    public string log {get;set;}
    public string[] actions {get;set;}
    public double pct {get;set;}
    public double completed {get;set;}
    public int saved_ps {get;set;}
    public string Icon {get {return key==0 ? "\xE753" : "\xE964";}}
    public string Accent {get {return key==0?"#275EB8":key==10?"#765395":"#08776C";}}
    public string Tone {get {return Scheduler.ColorOf(state);}}
    public string Production {get {return "";}}
    public string Percentage {get {return pct.ToString("0.0")+"%";}}
    public override string ToString() {return gpu+"  "+name+"  "+state+"  "+Percentage;}
}

public class Snapshot {
    public QueueSnapshot queue {get;set;}
    public Job[] jobs {get;set;}
    public Record[] history {get;set;}
    public Record[] backups {get;set;}
    public int active {get;set;}
    public double percent {get;set;}
    public double free {get;set;}
    public string total {get;set;}
    public string remaining {get;set;}
    public string note {get;set;}
    public string updated {get;set;}
    public string error {get;set;}
}

public partial class Scheduler {
    const string Product="Peptide Studio Compute Scheduler";
    const string Identity=@"Local\PeptideStudio.Public.Scheduler.1";
    static readonly string Bin=AppDomain.CurrentDomain.BaseDirectory;
    static readonly string Root=Path.GetFullPath(Path.Combine(Bin,@"..\"));
    static readonly string Python=Path.Combine(Root,@".venv\Scripts\python.exe");
    static readonly string Diagnostics=Path.Combine(Root,@"scheduler.log");
    static readonly JavaScriptSerializer Json = new JavaScriptSerializer();
    readonly Window window;
    readonly Grid[] pages;
    readonly ListBox jobs,records;
    readonly RadioButton active,history,backups;
    readonly DispatcherTimer poll = new DispatcherTimer();
    readonly HashSet<int> busy=new HashSet<int>();
    Snapshot current;
    Process reader;
    DateTime alertUntil;
    bool renewing, fetching, closing, healthy;
    string historyKey="";
    int selected=0;

    [DllImport("user32.dll")] static extern bool SetForegroundWindow(IntPtr hWnd);

    public static string ColorOf(string s) {
        switch (s) {
        case "Running": case "Complete": case "Verified": case "Accepted": return "#096D58";
        case "Error": case "Failed": case "Unavailable": case "Status stale": case "Interrupted":
        case "Invalid status": case "Cancelled": case "Blocked": return "#A33E30";
        default: return "#895510";
        }
    }
    static void Log(Exception ex) {
        try {File.AppendAllText(Diagnostics,DateTime.Now.ToString("s")+" "+ex+"\n");} catch {}
    }
    T Get<T>(string id) where T:FrameworkElement {return (T)window.FindName(id);}
    Button Btn(string id){return Get<Button>(id);}
    void Text(string id,string value) {
        TextBlock box=Get<TextBlock>(id);
        box.Text=value; box.ToolTip=value;
    }

    Scheduler() {
        using (Stream src=Assembly.GetExecutingAssembly().GetManifestResourceStream("Scheduler.xaml"))
            window=(Window)XamlReader.Load(src);
        pages=new[]{Get<Grid>("MainPage"),Get<Grid>("QueuePage"),Get<Grid>("RecordPage"),Get<Grid>("CampaignPage")};
        window.MaxHeight=SystemParameters.WorkArea.Height;
        window.Width=Math.Min(window.Width,SystemParameters.WorkArea.Width-18);
        window.Height=Math.Min(window.Height,SystemParameters.WorkArea.Height-12);
        window.MinWidth=Math.Min(window.MinWidth,SystemParameters.WorkArea.Width-18);
        window.MinHeight=Math.Min(window.MinHeight,SystemParameters.WorkArea.Height-12);
        jobs=Get<ListBox>("Jobs"); records=Get<ListBox>("Records");
        active=Get<RadioButton>("ActiveTab"); history=Get<RadioButton>("HistoryTab"); backups=Get<RadioButton>("BackupTab");
        jobs.SelectionChanged+=delegate{
            if (!renewing && jobs.SelectedItem!=null) {selected=((Job)jobs.SelectedItem).key; Details();}
        };
        records.SelectionChanged+=delegate{RecordButton();};
        records.MouseDoubleClick+=delegate{OpenSelected();};
        records.PreviewKeyDown+=(o,e)=>{if(e.Key==Key.Enter){ OpenSelected(); e.Handled=true; }};
        active.Checked+=delegate{Page();}; history.Checked+=delegate{Page();}; backups.Checked+=delegate{Page();};
        Btn("Refresh").Click+=delegate{Refresh();};
        Btn("Pause").Click+=delegate{Command("pause");};
        Btn("Resume").Click+=delegate{Command("resume");};
        Btn("CancelJob").Click+=delegate{Command("cancel");};
        Btn("Folder").Click+=delegate{if (Selected()!=null) Open(Selected().folder);};
        Btn("ViewLog").Click+=delegate{if (Selected()!=null) Open(Selected().log);};
        Btn("OpenRecord").Click+=delegate{OpenSelected();};
        Btn("RepeatRecord").Click+=delegate{FromRecord(false);};
        Btn("AdaptRecord").Click+=delegate{FromRecord(true);};
        Get<TextBox>("SearchHistory").TextChanged+=delegate{historyKey="";ShowRecords();};
        Btn("ClearHistorySearch").Click+=delegate{Get<TextBox>("SearchHistory").Clear();};
        Get<CheckBox>("IncludeEvents").Click+=delegate{historyKey="";ShowRecords();};
        SetupQueue();
        SetupCampaigns();
        Page();
        window.PreviewKeyDown+=(o,e)=>{
            if(e.Key==Key.F5){ Refresh();e.Handled=true; }
            if(Keyboard.Modifiers==ModifierKeys.Control) {
                if(e.Key==Key.D1) active.IsChecked=true;
                if(e.Key==Key.D2) history.IsChecked=true;
                if(e.Key==Key.D3) backups.IsChecked=true;
                if(e.Key==Key.D4) queueTab.IsChecked=true;
                if(e.Key==Key.D5){
                    campaignTab.IsChecked=true;
                    if(!runPicker.Focus())Btn("OpenCampaignEditor").Focus();
                    e.Handled=true;
                }
                if(e.Key==Key.F&&campaignTab.IsChecked==true){
                    var filter=Get<TextBox>("CampaignFilter");
                    filter.Focus();filter.SelectAll();e.Handled=true;
                }
                if(e.Key==Key.N){e.Handled=true;NewTask(null,false);}
            }
        };
        window.Closed+=delegate{closing=true;poll.Stop();CloseReader();};
        poll.Interval=TimeSpan.FromSeconds(4);
        poll.Tick+=delegate{Refresh();};
        Details();
    }

    static Process Begin(string args){
        var info=new ProcessStartInfo(Python,"-X utf8 -B -u studio_bridge.py "+args) {
            WorkingDirectory=Root, UseShellExecute=false,CreateNoWindow=true, WindowStyle=ProcessWindowStyle.Hidden,
            RedirectStandardInput=true, RedirectStandardOutput=true, RedirectStandardError=true,
            StandardOutputEncoding=new UTF8Encoding(false), StandardErrorEncoding=new UTF8Encoding(false)
        };
        var p=Process.Start(info);
        p.ErrorDataReceived+=(s,e)=>{if(!String.IsNullOrEmpty(e.Data))Log(new Exception(e.Data));};
        p.BeginErrorReadLine();
        return p;
    }
    void CloseReader(){
        var p=reader;reader=null;
        if(p!=null){try {p.StandardInput.Close();p.Dispose();} catch {}}
    }
    Snapshot Read(){
        if(reader==null || reader.HasExited){CloseReader();reader=Begin("watch");}
        reader.StandardInput.WriteLine("read");
        reader.StandardInput.Flush();
        string s=reader.StandardOutput.ReadLine();
        if(String.IsNullOrEmpty(s))throw new IOException("The local monitor stopped.");
        var data=Json.Deserialize<Snapshot>(s);
        if(!String.IsNullOrEmpty(data.error)||data.jobs==null||data.queue==null)
            throw new InvalidDataException(data.error??"No queue response.");
        return data;
    }
    async void Refresh(){
        if(campaignTab.IsChecked==true)RefreshCampaigns();
        if(fetching || closing)return;
        fetching=true;
        try {
            var model=await Task.Run(()=>Read());
            if(!closing)Present(model);
        } catch(Exception ex){
            Log(ex);healthy=false;CloseReader();
            if(!closing){
                Text("Running","Refresh pending");
                Text("Notice","Waiting for current job records. Retrying in 4 seconds.");
                Get<System.Windows.Shapes.Ellipse>("Health").Fill=Brushes.DarkOrange;
                Details();
            }
        } finally {fetching=false;}
    }

    void Present(Snapshot model){
        current=model;healthy=true;
        Text("Running",current.active+" running");
        Get<System.Windows.Shapes.Ellipse>("Health").Fill = current.active>0?Brushes.SeaGreen:Brushes.SlateGray;
        Text("Percent",current.percent.ToString("0.00")+"%");
        Text("Total",current.total);Text("Remaining",current.remaining);
        Text("Analysis",current.note);
        Get<ProgressBar>("PrimaryBar").Value=current.percent;
        Text("Disk",current.free.ToString("0.0")+" GiB free");
        Text("LastRead","Updated "+current.updated);
        renewing=true;
        bool hadFocus=jobs.IsKeyboardFocusWithin;
        jobs.ItemsSource=current.jobs;
        jobs.SelectedItem=Selected()??current.jobs.FirstOrDefault();
        if(jobs.SelectedItem!=null) selected=((Job)jobs.SelectedItem).key;
        renewing=false;
        if(hadFocus) jobs.Focus();
        if(DateTime.Now>=alertUntil){
            Text("Notice",current.queue.status+"   ·   "+current.queue.waiting+" waiting");
        }
        Details();
        PaintQueue();
        if(history.IsChecked==true || backups.IsChecked==true) ShowRecords();
    }
    Job Selected(){return current==null?null:current.jobs.FirstOrDefault(x=>x.key==selected);}
    void Details(){
        Job x=Selected();
        bool pending=x!=null && busy.Contains(x.key);
        if(x==null){Text("Choice","No active tasks"); Text("Detail","Use Add task to configure a job.");}
        if(x!=null) {
            Text("Choice",x.gpu+"    /    "+x.name+"    ·    "+x.role);
            Text("Detail",pending?"Sending the request. The other tasks will continue.":x.message);
            Btn("Folder").Content="Run folder";
            Btn("Resume").Content=x.state.EndsWith("pending")?"Keep running":x.state=="Cancelled"?"Restore":"Resume";
        }
        Btn("Pause").IsEnabled=x!=null&&healthy&&!pending&&x.actions.Contains("pause");
        Btn("Resume").IsEnabled=x!=null&&healthy&&!pending&&x.actions.Contains("resume");
        Btn("CancelJob").IsEnabled=x!=null&&healthy&&!pending&&x.actions.Contains("cancel");
        Btn("Folder").IsEnabled=x!=null&&Directory.Exists(x.folder);
        Btn("ViewLog").IsEnabled=x!=null&&File.Exists(x.log);
    }
    async void Command(string action) {
        var x=Selected();
        if(x==null || !healthy || !x.actions.Contains(action) || busy.Contains(x.key)) return;
        if(action=="cancel"&&MessageBox.Show(window,"Cancel "+x.name+"? Saved output will remain on disk.",Product,
           MessageBoxButton.YesNo,MessageBoxImage.Warning,MessageBoxResult.No)!=MessageBoxResult.Yes)return;
        busy.Add(x.key);Details();
        try {
            var task=current.queue.items.FirstOrDefault(w=>w.id==x.id);
            if(task==null)throw new InvalidOperationException("Refresh the queue first.");
            await Task.Run(()=>Call(new{action=action=="resume"?"release":action,id=task.id}));
            Notify("Request sent.");
        } catch(Exception ex) {
            Log(ex);Notify("Action not confirmed. Check task history.");
            if(!closing)MessageBox.Show(window,ex.Message,Product);
        } finally {busy.Remove(x.key);if(!closing){Details();Refresh();}}
    }
    void Notify(string text){alertUntil=DateTime.Now.AddSeconds(12);Text("Notice",text);}
    void Page(){
        bool tasks=active.IsChecked==true;
        bool queue=queueTab.IsChecked==true;
        // Leave only the current page in the visual and accessibility trees.
        bool campaigns=campaignTab.IsChecked==true;
        var page=pages[tasks?0:queue?1:campaigns?3:2];
        var container=pageContainer??(pageContainer=(Grid)window.Content);
        foreach(var other in pages)if(other!=page&&container.Children.Contains(other))container.Children.Remove(other);
        if(!container.Children.Contains(page))container.Children.Add(page);
        page.Visibility=Visibility.Visible;
        historyKey="";
        if(campaigns)RefreshCampaigns();
        else if(queue)PaintQueue();
        else if(!tasks)ShowRecords();
    }
    Grid pageContainer;
    void FromRecord(bool adapt){
        var item=records.SelectedItem as Record;
        if(item!=null&&!String.IsNullOrEmpty(item.sourceId))NewTask(null,false,item.sourceId,adapt);
    }
    void ShowRecords(){
        if(current==null)return;
        bool files=backups.IsChecked==true;
        var events=files?current.backups:current.history;
        if(!files){
            var filter=Get<TextBox>("SearchHistory").Text.Trim();
            bool all=Get<CheckBox>("IncludeEvents").IsChecked==true;
            events=events.Where(r=>(all||!String.IsNullOrEmpty(r.sourceId))&&
                (r.title+" "+r.taskType+" "+r.detail+" "+r.state).IndexOf(filter,StringComparison.OrdinalIgnoreCase)>=0).ToArray();
        }
        string key=files+":"+String.Join("|",events.Select(x=>x.sourceId+x.ToString()));
        if(historyKey==key)return;
        var old=historyKey==""?null:records.SelectedItem as Record;
        historyKey=key;
        Text("RecordTitle",files?"Output folders":"Task history");
        Get<StackPanel>("HistoryFilter").Visibility=files?Visibility.Collapsed:Visibility.Visible;
        Btn("RepeatRecord").Visibility=Btn("AdaptRecord").Visibility=files?Visibility.Collapsed:Visibility.Visible;
        Text("RecordType",files?"Task":"Task");
        Text("RecordDetails",files?"Details":"Task type and settings");
        Text("RecordHint",files?
            "Job folders contain results, logs and available checkpoints.":
            "Repeat a task with its saved inputs, or use it as a template for another structure.");
        records.ItemsSource=events;
        records.SelectedItem=old==null?events.FirstOrDefault():events.FirstOrDefault(r=>r.ToString()==old.ToString())??events.FirstOrDefault();
        Text("RecordCount",files ? events.Length+" job folders" : events.Length==0?"No matching tasks":events.Length+" history entries");
        RecordButton();
    }
    void RecordButton(){
        Record r=records.SelectedItem as Record;
        Btn("RepeatRecord").IsEnabled=Btn("AdaptRecord").IsEnabled=r!=null&&!String.IsNullOrEmpty(r.sourceId);
        Btn("OpenRecord").IsEnabled=r!=null&&!String.IsNullOrEmpty(r.path);
        Btn("OpenRecord").Content=backups.IsChecked==true?"Open folder":r!=null&&Directory.Exists(r.path)?"Open results":"Open report";
    }
    void OpenSelected(){
        Record r=records.SelectedItem as Record;
        if(r!=null&&!String.IsNullOrEmpty(r.path)) Open(r.path);
    }
    void Open(string path){
        try {
            string file=Path.GetFullPath(path);
            if(!file.StartsWith(Root,StringComparison.OrdinalIgnoreCase)) throw new IOException("File is outside this project.");
            var ext=Path.GetExtension(file).ToLowerInvariant();
            if(Directory.Exists(file)||new[]{".html",".png",".mp4"}.Contains(ext))Process.Start(new ProcessStartInfo(file){UseShellExecute=true});
            else if(File.Exists(file)&&new[]{".csv",".sdf",".pdbqt",".npz",".pdb"}.Contains(ext))
                Process.Start(new ProcessStartInfo("explorer.exe","/select,\""+file+"\""){UseShellExecute=false});
            else if(File.Exists(file)&&new[]{".txt",".json",".log"}.Contains(ext))
                Process.Start(new ProcessStartInfo("notepad.exe","\""+file+"\""){UseShellExecute=false});
            else throw new IOException("This file is unavailable.");
        } catch(Exception ex) { MessageBox.Show(window,ex.Message,Product); }
    }

    void Proof() {
        Present(Read());
        var content=(FrameworkElement)window.Content;
        window.Content=null;
        content.Resources.MergedDictionaries.Add(window.Resources);
        TextElement.SetFontFamily(content,window.FontFamily);
        TextElement.SetFontSize(content,window.FontSize);
        TextElement.SetForeground(content,window.Foreground);
        TextOptions.SetTextFormattingMode(content,TextFormattingMode.Display);
        content.UseLayoutRounding=true;
        content.SnapsToDevicePixels=true;
        ((Grid)content).Background=window.Background;
        foreach(var mode in new[]{"tasks","history","backups","queue","compact"}){
            if(mode=="history")history.IsChecked=true;
            else if(mode=="backups")backups.IsChecked=true;
            else if(mode=="queue")queueTab.IsChecked=true;
            else active.IsChecked=true;
            if(mode=="compact") jobs.SelectedIndex=1;
            int w=mode=="compact"?905:1044, h=mode=="compact"?570:705;
            content.Measure(new Size(w,h));content.Arrange(new Rect(0,0,w,h));content.UpdateLayout();
            var bmp=new RenderTargetBitmap(w,h,96,96,PixelFormats.Pbgra32);
            bmp.Render(content);
            var png=new PngBitmapEncoder();png.Frames.Add(BitmapFrame.Create(bmp));
            using(var file=File.Create(Path.Combine(Bin,mode+".png")))png.Save(file);
        }
        CloseReader();
        ProofForm();
    }

    [STAThread] public static int Main(string[] args){
        Thread.CurrentThread.CurrentCulture = CultureInfo.GetCultureInfo("en-US");
        bool proof=args.Contains("--proof")||args.Contains("--proof-campaigns");
        bool own;
        using(var mutex=new Mutex(true,Identity,out own))
        using(var restore=new EventWaitHandle(false,EventResetMode.AutoReset,Identity+".Show")){
            if(!own&&!proof){restore.Set();return 0;}
            try {
                Process.GetCurrentProcess().PriorityClass=ProcessPriorityClass.BelowNormal;
                var app=new Application();
                // Keep the simulation GPUs available to OpenMM.
                RenderOptions.ProcessRenderMode=RenderMode.SoftwareOnly;
                var ui=new Scheduler();
                if(args.Contains("--proof-campaigns")){ui.ProofCampaigns();return 0;}
                if(proof){ui.Proof();return 0;}
                if(args.Contains("--history"))ui.history.IsChecked=true;
                if(args.Contains("--queue"))ui.queueTab.IsChecked=true;
                if(args.Contains("--campaigns"))ui.campaignTab.IsChecked=true;
                var listener=ThreadPool.RegisterWaitForSingleObject(restore,(o,t)=>ui.window.Dispatcher.BeginInvoke(new Action(()=>{
                    if(ui.window.WindowState==WindowState.Minimized)ui.window.WindowState=WindowState.Normal;
                    ui.window.Show();ui.window.Activate();
                    SetForegroundWindow(new WindowInteropHelper(ui.window).Handle);
                })),null,-1,false);
                ui.window.ContentRendered+=delegate{ui.poll.Start();ui.Refresh();};
                app.DispatcherUnhandledException+=(s,e)=>{Log(e.Exception);e.Handled=true;ui.Notify("The view could not refresh. See scheduler.log.");};
                int code=app.Run(ui.window);
                listener.Unregister(null);
                return code;
            }catch(Exception ex){
                Log(ex);
                if(!proof) MessageBox.Show("Could not open the scheduler. See scheduler.log.\n\n"+ex.Message,Product);
                return 1;
            }
        }
    }
}
