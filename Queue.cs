using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using System.Windows;
using System.Windows.Controls;
using System.Web.Script.Serialization;

public class QueueSnapshot {
    public WorkItem[] items {get;set;}
    public bool paused {get;set;}
    public bool stale {get;set;}
    public int waiting {get;set;}
    public string status {get;set;}
}

public class WorkItem {
    public string id {get;set;}
    public string name {get;set;}
    public string kind {get;set;}
    public string title {get;set;}
    public string state {get;set;}
    public string message {get;set;}
    public string folder {get;set;}
    public string log {get;set;}
    public string stamp {get;set;}
    public string device {get;set;}
    public string target {get;set;}
    public string assigned {get;set;}
    public string caption {get;set;}
    public int idle {get;set;}
    public string peptide {get;set;}
    public int pausable {get;set;}
    public double pct {get;set;}
    public double updated {get;set;}
    public bool finished {get;set;}
    public Dictionary<string,object> @params {get;set;}
    public string Index {get;set;}
    public bool Movable {get{return state=="Held"||state=="Queued"||state=="Paused";}}
    public bool designer {get;set;}
    public bool planned {get;set;}
    public bool Editable {get{return !planned&&!designer&&(state=="Held"||state=="Queued")&&!Directory.Exists(folder);}}
    public string Tone {get{return Scheduler.ColorOf(state);}}
    public string Subtitle {get{return (planned?"Campaign · ":"")+(name==title?stamp:title);}}
    public string DeviceCaption {get{return caption??(device=="gpu"?"Local GPU":"Local CPU");}}
    public string StatusText {get{return idle!=0&&(state=="Running"||state=="Queued")?"Waiting for idle":state;}}
    public string Percent {get{return pct==0&&state=="Running"?"Working":pct.ToString("0.#")+"%";}}
    public string Protein {get{return String.IsNullOrEmpty(peptide)?"—":peptide;}}
    public override string ToString(){return name+" "+DeviceCaption+" "+state;}
}

public class Spec {
    public string id {get;set;}
    public string title {get;set;}
    public string description {get;set;}
    public string resource {get;set;}
    public Field[] fields {get;set;}
    public Preset[] presets {get;set;}
    public string Group {get{
        if(id=="inspect"||id=="md_prepare"||id.StartsWith("dock_prep")||id=="dock_receptors"||id=="dock_ligands")return "Preparation";
        if(id.StartsWith("md"))return "Simulation";
        if(id.StartsWith("design_")||id=="library_build"||id=="dock_library")return "Design";
        if(id.StartsWith("dock"))return "Docking";
        if(id.StartsWith("visual_")||id=="analysis_viewer"||id=="analysis_movie"||id=="analysis_compare")return "Visualization";
        return "Analysis";
    }}
    public override string ToString(){return title;}
}
public class Preset {
    public string name {get;set;}
    public Dictionary<string,object> values {get;set;}
    public override string ToString(){return name;}
}
public class Field {
    public string key {get;set;}
    public string kind {get;set;}
    public string label {get;set;}
    public string help {get;set;}
    public string[] options {get;set;}
    public object @default {get;set;}
    public object min {get;set;}
    public object max {get;set;}
    public bool optional {get;set;}
    public bool allowPdb {get;set;}
    public bool models {get;set;}
    public Dictionary<string,object> when {get;set;}
}
public class Hit {
    public string chains {get;set;}
    public string organisms {get;set;}
    public string components {get;set;}
    public string reason {get;set;}
    public bool bundled {get;set;}
    public string code {get;set;}
    public string title {get;set;}
    public string detail {get;set;}
    public bool protein {get;set;}
    public override string ToString(){return code+" "+title;}
}
public class Reply {
    public double[][] points {get;set;}
    public string[] legend {get;set;}
    public CampaignRun[] runs {get;set;}
    public DeviceInfo[] devices {get;set;}
    public string email {get;set;}
    public string message {get;set;}
    public string[] accounts {get;set;}
    public bool busy {get;set;}
    public bool ready {get;set;}
    public string warning {get;set;}
    public string id {get;set;}
    public string path {get;set;}
    public string error {get;set;}
    public Spec[] types {get;set;}
    public WorkItem saved {get;set;}
    public bool adapted {get;set;}
    public string protocol {get;set;}
    public string[] models {get;set;}
    public Dictionary<string,string> structures {get;set;}
    public Dictionary<string,string> repairedModels {get;set;}
    public string[] recent {get;set;}
    public Hit[] hits {get;set;}
    public int total {get;set;}
}

public partial class Scheduler {
    RadioButton queueTab;
    ListBox workList;
    CheckBox showDone;
    bool submitting,adding;
    string wantedId="",queueKey="";
    DateTime lastRecovery;

    static Reply Call(object data) {
        var json=new JavaScriptSerializer{MaxJsonLength=32*1024*1024};
        string payload=Convert.ToBase64String(Encoding.UTF8.GetBytes(json.Serialize(data)));
        var info=new ProcessStartInfo(Python,"-X utf8 -u -B studio_queue.py"){
            WorkingDirectory=Root,UseShellExecute=false,CreateNoWindow=true,
            RedirectStandardInput=true,RedirectStandardOutput=true,RedirectStandardError=true,
            StandardOutputEncoding=new UTF8Encoding(false),StandardErrorEncoding=new UTF8Encoding(false)
        };
        using(var p=Process.Start(info)){
            var err=p.StandardError.ReadToEndAsync();
            p.StandardInput.WriteLine(payload);p.StandardInput.Close();
            var s=p.StandardOutput.ReadToEnd().Trim(); p.WaitForExit();
            if(String.IsNullOrWhiteSpace(s))throw new InvalidDataException("Unable to read the scheduler response. "+err.Result);
            var reply=json.Deserialize<Reply>(s);
            if(!String.IsNullOrEmpty(reply.error))throw new InvalidOperationException(reply.error);
            return reply;
        }
    }

    void SetupQueue(){
        Btn("Settings").Click+=delegate{OpenSettings();};
        queueTab=Get<RadioButton>("QueueTab");
        workList=Get<ListBox>("QueueItems");showDone=Get<CheckBox>("ShowDone");
        queueTab.Checked+=delegate{Page();};
        showDone.Click+=delegate{PaintQueue();};
        workList.SelectionChanged+=delegate{QueueButtons();};
        workList.MouseDoubleClick+=delegate{OpenQueueItem(true);};
        Btn("AddTask").Click+=delegate{NewTask(null,false);};
        Btn("NewTask").Click+=delegate{NewTask(null,false);};
        Btn("QCopy").Click+=delegate{NewTask(Picked(),false);};
        Btn("QEdit").Click+=delegate{OpenQueueItem(false);};
        Btn("QFolder").Click+=delegate{if(Picked()!=null)Open(Picked().folder);};
        Btn("QLog").Click+=delegate{if(Picked()!=null)Open(Picked().log);};
        Btn("QUp").Click+=delegate{UpdateQueue("up");};
        Btn("QDown").Click+=delegate{UpdateQueue("down");};
        Btn("QHold").Click+=delegate{
            var w=Picked();if(w!=null)UpdateQueue(w.state=="Running"?"pause":w.state=="Queued"?"hold":"release");
        };
        Btn("QCancel").Click+=delegate{UpdateQueue("cancel");};
        Btn("ToggleDispatch").IsEnabled=false;
        Btn("ToggleDispatch").Click+=delegate{
            if(current!=null&&current.queue!=null)UpdateQueue(current.queue.paused?"startQueue":"pauseQueue");
        };
    }

    WorkItem Picked(){return workList.SelectedItem as WorkItem;}

    void OpenQueueItem(bool duplicateReadOnly){
        var item=Picked();
        if(item==null)return;
        if(item.planned){
            campaignTask=item.id;
            campaignTab.IsChecked=true;
        }else if(item.Editable||duplicateReadOnly)NewTask(item,item.Editable);
    }

    void QueueButtons(){
        var w=Picked();
        Get<Border>("QueueActions").Visibility=w==null?Visibility.Collapsed:Visibility.Visible;
        Btn("ToggleDispatch").IsEnabled=!submitting&&current!=null&&current.queue!=null;
        if(w==null)return;
        Text("QWhen",w.stamp);
        Text("QName",w.name+"    ·    "+w.DeviceCaption);
        Text("QDetail",w.message);
        Btn("QFolder").IsEnabled=Directory.Exists(w.folder);
        Btn("QLog").IsEnabled=File.Exists(w.log);
        var ordered=workList.Items.Cast<WorkItem>().Where(x=>x.Movable).ToList();
        int i=ordered.IndexOf(w);
        Btn("QUp").IsEnabled=!submitting&&i>0;
        Btn("QDown").IsEnabled=!submitting&&i>=0&&i+1<ordered.Count;
        Btn("QCopy").IsEnabled=!submitting;
        Btn("QEdit").IsEnabled=!submitting&&(w.Editable||w.planned);
        Btn("QEdit").Content=w.planned?"Campaign":"Edit";
        Btn("QEdit").ToolTip=w.planned?"View the stage in its campaign. Duplicate the plan in Designer to change its settings.":"Edit this queued task.";
        Btn("QCancel").IsEnabled=!submitting&&!w.finished&&w.state!="Cancelling";
        Btn("QHold").IsEnabled=!submitting&&(w.Movable||(w.state=="Running"&&w.pausable!=0));
        Btn("QHold").Content=w.state=="Held"?"Release":w.state=="Paused"?"Resume":w.state=="Running"?"Pause":"Hold";
        Btn("QHold").ToolTip=w.state=="Running"?(w.kind.StartsWith("dock")?"Pause between searches.":"Stop after a saved dynamics checkpoint."):"Skip this item until released.";
    }

    void PaintQueue(){
        if(current==null||current.queue==null)return;
        var q=current.queue;
        if(q.stale&&!closing&&(DateTime.Now-lastRecovery).TotalSeconds>45){
            lastRecovery=DateTime.Now;
            Task.Run(()=>{try{Call(new{action="recover"});}catch(Exception ex){Log(ex);}});
        }
        int n=q.items.Count(x=>!x.finished);
        queueTab.Content=n>0?"Queue ("+n+")":"Queue";
        if(queueTab.IsChecked!=true)return;
        Btn("ToggleDispatch").Content=q.paused?"Resume queue":"Pause queue";
        Text("QueueState",q.status+"    ·    "+q.items.Count(x=>!x.finished&&!x.Movable)+" active    ·    "+q.waiting+" waiting    ·    "+
             q.items.Count(x=>x.state=="Held"||x.state=="Paused")+" on hold    ·    "+q.items.Count(x=>x.finished)+" finished");
        var rows=q.items.Where(x=>!x.finished||showDone.IsChecked==true).OrderBy(x=>x.finished?2:x.Movable?1:0).ThenBy(x=>x.finished?-x.updated:0).ToArray();
        string key=String.Join(",",rows.Select(x=>x.id+x.state+x.message+x.updated+x.pct+x.DeviceCaption+x.idle+x.planned));
        if(key!=queueKey||wantedId!=""){
            string pick=wantedId!=""?wantedId:Picked()==null?"":Picked().id;
            int index=0;foreach(var w in rows)w.Index=w.Movable?(++index).ToString():"·";
            workList.ItemsSource=rows;
            workList.SelectedItem=rows.FirstOrDefault(x=>x.id==pick)??rows.FirstOrDefault();
            if(wantedId!=""&&Picked()!=null&&Picked().id==wantedId){workList.ScrollIntoView(Picked());wantedId="";}
            queueKey=key;
        }
        Get<StackPanel>("QueueEmpty").Visibility=rows.Length==0?Visibility.Visible:Visibility.Collapsed;
        QueueButtons();
    }

    async void UpdateQueue(string action){
        if(submitting)return;
        var w=Picked();
        if(w==null&&!action.EndsWith("Queue"))return;
        if(action=="cancel"&&MessageBox.Show(window,"Cancel "+w.name+"?\n\nPartial output stays on disk. Other tasks will continue.",Product,
           MessageBoxButton.YesNo,MessageBoxImage.Warning,MessageBoxResult.No)!=MessageBoxResult.Yes)return;
        submitting=true;QueueButtons();
        try{
            await Task.Run(()=>Call(new{action=action,id=w==null?"":w.id,confirm=false}));
            if(action.EndsWith("Queue"))Notify(action=="pauseQueue"?"Queue paused. Active work continues.":"Queue resumed.");
        }catch(Exception ex){MessageBox.Show(window,ex.Message,Product);}
        finally{submitting=false;QueueButtons();Refresh();}
    }

    async void NewTask(WorkItem old,bool edit,string saved="",bool adapt=false) {
        if(adding||submitting)return;
        adding=true;
        try{
            if(old!=null)saved="job:"+old.id;
            var data=await Task.Run(()=>Call(new{action="catalog",saved=saved,adapt=adapt}));
            if(closing)return;
            var form=new TaskForm(this,data,data.saved,edit,false);
            if(form.Show()){
                wantedId=form.Id;
                queueTab.IsChecked=true;
                Refresh();
                Notify(edit?"Updated task settings.":"Added to the queue. Results will be saved in a separate folder.");
            }
        }catch(Exception ex){Log(ex);if(!closing)MessageBox.Show(window,ex.Message,Product);}
        finally{adding=false;}
    }
}
