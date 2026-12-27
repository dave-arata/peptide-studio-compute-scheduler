using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Documents;
using System.Windows.Input;
using System.Windows.Media;
using System.Windows.Media.Imaging;

// Read-only projection of a reusable plan. Never deserialize or run its task parameters.
public sealed class CampaignRun {
    public string id {get;set;}
    public string name {get;set;}
    public string state {get;set;}
    public double progress {get;set;}
    public CampaignStep[] stages {get;set;}
    public override string ToString(){
        return name+"   ·   "+(id??"").Substring(0,Math.Min((id??"").Length,8));
    }
}

public sealed class CampaignStep : INotifyPropertyChanged {
    public string id {get;set;}
    public string name {get;set;}
    public string kind {get;set;}
    public string state {get;set;}
    public double progress {get;set;}
    public string worker {get;set;}
    public string checkpoint {get;set;}
    public string analysis {get;set;}
    public string reason {get;set;}
    public string taskId {get;set;}
    public string Tone {get{return Scheduler.ColorOf(state);}}
    public string Percent {get{return progress.ToString("0.#")+"%";}}
    public string Caption {get;set;}
    public string KindText {get{
        if(kind=="inspect")return "Structure inspection";
        if(kind=="md_dynamics")return "Molecular dynamics";
        if(kind=="md_prepare")return "Simulation preparation";
        if(kind=="md_benchmark")return "Simulation benchmark";
        return String.IsNullOrWhiteSpace(kind)?"":Char.ToUpperInvariant(kind[0])+kind.Substring(1).Replace('_',' ');
    }}
    public string WorkerText {get{
        if(!String.IsNullOrWhiteSpace(Caption))return Caption;
        if(worker=="auto")return "Automatic";
        if(worker=="local")return "This computer";
        return String.IsNullOrWhiteSpace(worker)?"Unassigned":worker;
    }}
    public string CheckpointText {get{return String.IsNullOrWhiteSpace(checkpoint)?"None recorded":checkpoint;}}
    public string AnalysisText {get{return String.IsNullOrWhiteSpace(analysis)?"—":analysis;}}
    public string Message {get{
        var context="Worker "+WorkerText+"   ·   Verified checkpoint "+CheckpointText+"   ·   Analysis "+AnalysisText;
        return String.IsNullOrWhiteSpace(reason)?context:reason+Environment.NewLine+context;
    }}
    public override string ToString(){
        return String.Join("   ",new[]{name,KindText,state,Percent,WorkerText,checkpoint,analysis,reason,taskId});
    }
    public event PropertyChangedEventHandler PropertyChanged;
    public void Update(CampaignStep s) {
        if(ToString()==s.ToString()&&progress==s.progress&&worker==s.worker&&kind==s.kind)return;
        Caption=s.Caption;
        name=s.name;kind=s.kind;state=s.state;progress=s.progress;worker=s.worker;
        checkpoint=s.checkpoint;analysis=s.analysis;reason=s.reason;taskId=s.taskId;
        var changed=PropertyChanged;
        if(changed!=null)changed(this,new PropertyChangedEventArgs(""));
    }
}

public partial class Scheduler {
    RadioButton campaignTab;
    ComboBox runPicker;
    ListBox stageList;
    TextBox stageFilter;
    bool loadingRuns,paintingRuns,proofCampaigns;
    CampaignRun[] campaignRuns=new CampaignRun[0];
    string shownRun="",campaignTask="";
    void SetupCampaigns(){
        campaignTab=Get<RadioButton>("CampaignTab");
        runPicker=Get<ComboBox>("CampaignRun");
        stageList=Get<ListBox>("CampaignStages");
        stageFilter=Get<TextBox>("CampaignFilter");
        campaignTab.Checked+=delegate{Page();};
        runPicker.SelectionChanged+=delegate{
            if(!paintingRuns){stageFilter.Clear();PaintStages();}
        };
        stageList.SelectionChanged+=delegate{if(!paintingRuns)StageDetails();};
        stageFilter.TextChanged+=delegate{if(!paintingRuns)PaintStages();};
        stageFilter.KeyDown+=(sender,e)=>{
            if(e.Key==Key.Escape && stageFilter.Text.Length>0){stageFilter.Clear();e.Handled=true;}
            if(e.Key==Key.Enter && stageList.Items.Count>0){
                stageList.ScrollIntoView(stageList.SelectedItem);
                stageList.UpdateLayout();
                var item=stageList.ItemContainerGenerator.ContainerFromItem(stageList.SelectedItem) as ListBoxItem;
                if(item!=null)item.Focus();
                e.Handled=true;
            }
        };
        Btn("OpenCampaignEditor").Click+=delegate{OpenEditor();};
        Btn("RefreshCampaigns").Click+=delegate{RefreshCampaigns();};
        Btn("CampaignQueue").Click+=delegate{
            var stage=stageList.SelectedItem as CampaignStep;
            var job=stage==null?null:CampaignJob(stage.taskId);
            if(job==null){Notify("The original task is unavailable in this queue. Press F5 to refresh.");return;}
            if(job.finished)showDone.IsChecked=true;
            wantedId=job.id;
            queueTab.IsChecked=true;
            workList.Focus();
        };
        PaintStages();
        Text("CampaignEmptyHeading","Loading campaigns…");
        Text("CampaignEmptyHint","Reading the Scheduler queue.");
    }
    WorkItem CampaignJob(string key){
        if(String.IsNullOrEmpty(key)||current==null||current.queue==null||current.queue.items==null)return null;
        return current.queue.items.FirstOrDefault(x=>x.id==key);
    }
    void OpenEditor(){
        // The editor is installed separately. A launch never imports a plan or starts work.
        try {
            var home=Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
                                  "Programs","Peptide Studio Designer");
            Version newest=null;
            string exe=null;
            if(Directory.Exists(home))foreach(string folder in Directory.EnumerateDirectories(home)){
                Version release;
                if(!Version.TryParse(Path.GetFileName(folder),out release)||release<new Version(0,17,1)
                   ||(newest!=null&&release<=newest))continue;
                var candidate=Path.Combine(folder,"Peptide Studio - Designer.exe");
                if(File.Exists(candidate)){exe=candidate;newest=release;}
            }
            if(exe==null)throw new FileNotFoundException();
            Process.Start(new ProcessStartInfo(exe,"--campaigns"){
                WorkingDirectory=Path.GetDirectoryName(exe),UseShellExecute=false
            });
            Notify("Opening Research Campaigns in Designer. Use the same Scheduler folder in both apps.");
        } catch(Exception){
            MessageBox.Show(window,"Install Peptide Studio Designer 0.17.1 or later to edit plans. "+
                "Open Research Campaigns and connect to this Scheduler folder."+Environment.NewLine+Root,
                "Research Campaigns",MessageBoxButton.OK,MessageBoxImage.Information);
        }
    }
    async void RefreshCampaigns(){
        if(closing||loadingRuns||proofCampaigns||runPicker.IsDropDownOpen)return;
        loadingRuns=true;
        try{
            var reply=await Task.Run(()=>Call(new{action="plans",op="list"}));
            if(closing||campaignTab.IsChecked!=true||runPicker.IsDropDownOpen)return;
            if(reply.runs==null)throw new InvalidDataException("This Scheduler needs campaign support.");
            PresentCampaigns(reply.runs);
        }catch(Exception ex){
            if(closing)return;
            Text("CampaignRead","Campaign data unavailable · Retrying in 4 seconds");
            Get<TextBlock>("CampaignRead").ToolTip=ex.Message;
            if(campaignRuns.Length==0){
                Text("CampaignEmptyHeading","Unable to load campaigns");
                Text("CampaignEmptyHint","Check the Scheduler installation and press F5 to retry.");
            }else Text("CampaignRead","Showing the last known status · Refresh failed. Retrying in 4 seconds.");
        }finally{loadingRuns=false;}
    }
    void PresentCampaigns(CampaignRun[] next){
        string requested=campaignTask;
        campaignTask="";
        paintingRuns=true;
        try{
            var selected=runPicker.SelectedItem as CampaignRun;
            // Skip rebuilding the picker while only the progress counters change.
            if(!campaignRuns.Select(x=>x.id+"\n"+x.name).SequenceEqual(next.Select(x=>x.id+"\n"+x.name))){
                runPicker.ItemsSource=next;
                runPicker.SelectedItem=next.FirstOrDefault(x=>selected!=null&&selected.id==x.id)??next.FirstOrDefault();
            }
            campaignRuns=next;
            if(requested!=""){
                var owner=next.FirstOrDefault(r=>r.stages!=null&&r.stages.Any(s=>s.taskId==requested));
                if(owner!=null){
                    stageFilter.Clear();
                    runPicker.SelectedItem=runPicker.Items.Cast<CampaignRun>().First(r=>r.id==owner.id);
                }else Notify("No current campaign stage references this task.");
            }
        }finally{paintingRuns=false;}
        PaintStages();
        if(requested!=""){
            var step=stageList.Items.Cast<CampaignStep>().FirstOrDefault(s=>s.taskId==requested);
            if(step!=null){stageList.SelectedItem=step;stageList.ScrollIntoView(step);stageList.Focus();}
        }
        Text("CampaignRead","Read-only monitor · Updated "+DateTime.Now.ToString("HH:mm:ss")+" · F5 to refresh");
    }
    void PaintStages(){
        var chosen=runPicker.SelectedItem as CampaignRun;
        var run=campaignRuns.FirstOrDefault(x=>chosen!=null&&x.id==chosen.id);
        foreach(var id in new[]{"CampaignSummary","CampaignTools","CampaignColumns"})
            Get<FrameworkElement>(id).Visibility=run==null?Visibility.Collapsed:Visibility.Visible;
        var all=run==null||run.stages==null?new CampaignStep[0]:run.stages;
        foreach(var stage in all){
            var job=CampaignJob(stage.taskId);
            // Queue and plan polling are independent. Never show a caption for a previous worker.
            stage.Caption=job!=null&&(job.assigned==stage.worker||String.IsNullOrEmpty(job.assigned)&&job.target==stage.worker)?job.caption:null;
        }
        string filter=stageFilter.Text.Trim();
        var shown=all.Where(s=>(s.ToString()+"   "+s.kind+"   "+s.worker).IndexOf(filter,StringComparison.OrdinalIgnoreCase)>=0).ToArray();
        if(run!=null){
            Text("CampaignState",run.state);
            Text("CampaignPercent",run.progress.ToString("0.#")+"%");
            Text("CampaignCount",all.Count(s=>s.state=="Complete")+" of "+all.Length);
            Text("CampaignHeading",filter.Length==0?"Stages":"Stages · "+shown.Length+" of "+all.Length);
            Get<ProgressBar>("CampaignProgress").Value=run.progress;
            runPicker.ToolTip=run.name+Environment.NewLine+run.id;
        }
        Get<StackPanel>("CampaignEmpty").Visibility=shown.Length==0?Visibility.Visible:Visibility.Collapsed;
        Text("CampaignEmptyHeading",run==null?"No campaigns launched":all.Length==0?"No stages yet":"No matching stages");
        Text("CampaignEmptyHint",run==null?
            "Open the editor to create a plan or review a draft. Launched plans appear here automatically.":
            all.Length==0?"Press F5 to update.":"Clear the filter or search for a stage, worker or reason.");
        var rows=stageList.ItemsSource as CampaignStep[];
        string next=run==null?"":run.id;
        paintingRuns=true;
        try{
            if(next!=shownRun||rows==null||!rows.Select(s=>s.id).SequenceEqual(shown.Select(s=>s.id))){
                var previous=shownRun==next?stageList.SelectedItem as CampaignStep:null;
                stageList.ItemsSource=shown;
                stageList.SelectedItem=shown.FirstOrDefault(s=>previous!=null&&previous.id==s.id)??shown.FirstOrDefault();
                shownRun=next;
            }else{
                for(int i=0;i<shown.Length;i++)rows[i].Update(shown[i]);
            }
        }finally{paintingRuns=false;}
        StageDetails();
    }
    void StageDetails(){
        var item=stageList.SelectedItem as CampaignStep;
        Get<Border>("CampaignDetail").Visibility=item==null?Visibility.Collapsed:Visibility.Visible;
        if(item==null)return;
        Btn("CampaignQueue").Visibility=String.IsNullOrWhiteSpace(item.taskId)?Visibility.Collapsed:Visibility.Visible;
        Text("CampaignSelection",item.name+"   ·   "+item.state+
             (String.IsNullOrWhiteSpace(item.taskId)?"":"   ·   "+item.taskId));
        var details=Get<TextBox>("CampaignReason");
        if(details.Text!=item.Message)details.Text=item.Message;
    }

    // Entirely synthetic WPF render and interaction check. Never read or wake a real queue.
    void ProofCampaigns(){
        proofCampaigns=true;
        campaignTab.IsChecked=true;
        var content=(Grid)window.Content;
        window.Content=null;
        content.Resources.MergedDictionaries.Add(window.Resources);
        TextElement.SetFontFamily(content,window.FontFamily);
        TextElement.SetFontSize(content,window.FontSize);
        TextElement.SetForeground(content,window.Foreground);
        TextOptions.SetTextFormattingMode(content,TextFormattingMode.Display);
        content.UseLayoutRounding=true;
        content.Background=window.Background;
        Action<string,int,int> capture=(name,w,h)=>{
            content.Measure(new Size(w,h));content.Arrange(new Rect(0,0,w,h));content.UpdateLayout();
            var bmp=new RenderTargetBitmap(w,h,96,96,PixelFormats.Pbgra32);
            bmp.Render(content);
            var png=new PngBitmapEncoder();png.Frames.Add(BitmapFrame.Create(bmp));
            using(var file=File.Create(Path.Combine(Bin,name+".png")))png.Save(file);
        };
        PresentCampaigns(new CampaignRun[0]);
        capture("campaign-empty",905,570);
        var test=new CampaignRun{
            id="51ac21ef",name="Protein flexibility comparison",state="Running",progress=43.75,
            stages=new[]{
                new CampaignStep{id="01",name="Check coordinates",kind="inspect",worker="Local CPU",progress=100,state="Complete",analysis="Verified"},
                new CampaignStep{id="02",name="Repeat simulation",kind="md_dynamics",state="Running",progress=75,
                    worker="Workstation GPU",checkpoint="1,500 ps · 14:22",analysis="30 of 40 frames",taskId="f01ce781"},
                new CampaignStep{id="03",name="Measure contacts",kind="analysis",state="Waiting",progress=0,
                    reason="Waiting for Repeat simulation to complete and its output archive to pass verification.",analysis="Pending"},
                new CampaignStep{id="04",name="Compare results",kind="analysis",state="Blocked",progress=0,
                    reason="A required archive failed verification. Restore the original data before continuing.",analysis="Pending"}
            }
        };
        PresentCampaigns(new[]{test});
        stageList.SelectedIndex=2;
        PresentCampaigns(new[]{test});
        if(stageList.SelectedIndex!=2||!Get<TextBox>("CampaignReason").Text.StartsWith("Waiting for"))
            throw new Exception("Campaign selection was lost.");
        capture("campaigns",1044,705);
        stageList.SelectedIndex=1;
        capture("campaigns-compact",905,570);
        stageFilter.Text="failed verification";
        if(stageList.Items.Count!=1||!Get<TextBox>("CampaignReason").Text.Contains("Restore"))
            throw new Exception("Campaign stage filter failed.");
        stageFilter.Clear();
        if(stageList.Items.Count!=4)throw new Exception("Stage filter did not clear.");
        // Recreate a real refresh from independent parsed objects and verify the selected stage updates.
        var json=new System.Web.Script.Serialization.JavaScriptSerializer();
        var refreshed=json.Deserialize<Reply>(json.Serialize(new{runs=new[]{test}})).runs;
        refreshed[0].stages[3].reason="Archive restored. Waiting for approval.";
        PresentCampaigns(refreshed);
        if(stageList.SelectedIndex!=3||!Get<TextBox>("CampaignReason").Text.Contains("Archive restored"))
            throw new Exception("Campaign refresh lost the active stage or stale reason.");
        var linked=new WorkItem{id="f01ce781",planned=true,name="Repeat simulation",state="Queued",
            target="local",caption="Local GPU",kind="md_dynamics",title="Molecular dynamics"};
        current=new Snapshot{queue=new QueueSnapshot{items=new[]{linked},waiting=1,status="Ready"}};
        stageList.SelectedIndex=1;
        Btn("CampaignQueue").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
        if(linked.Editable||Picked()!=linked||queueTab.IsChecked!=true)
            throw new Exception("Campaign task link or edit lock failed.");
        capture("campaign-queue",905,570);
        OpenQueueItem(false);
        PresentCampaigns(new[]{test});
        if(stageList.SelectedIndex!=1||campaignTab.IsChecked!=true)
            throw new Exception("Reverse campaign link failed.");
    }
}
