using System;
using System.IO;
using System.Collections;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Media;
using System.Windows.Media.Imaging;
using System.Windows.Automation;
using System.Windows.Documents;
using System.Windows.Input;

public partial class Scheduler {
    static Brush ColorBrush(byte r,byte g,byte b){
        var brush=new SolidColorBrush(Color.FromRgb(r,g,b));
        brush.Freeze();
        return brush;
    }
    static readonly Brush BodyInk=ColorBrush(20,46,56);
    static readonly Brush Quiet=ColorBrush(74,100,112);
    static readonly Brush Green=ColorBrush(8,108,101);
    static readonly Brush Soft=ColorBrush(239,245,246);
    static readonly Brush Hairline=ColorBrush(212,225,230);
    static readonly Brush Warning=ColorBrush(159,52,33);
    static readonly Brush Dark=ColorBrush(16,41,55);
    static readonly Brush Accent=ColorBrush(158,233,215);

    static TextBlock TextLine(string value,double size,Brush color,bool strong=false) {
        var text=new TextBlock{Text=value,Foreground=color,FontSize=size,TextWrapping=TextWrapping.Wrap,
           TextTrimming=TextTrimming.None,VerticalAlignment=VerticalAlignment.Center};
        if(strong)text.FontWeight=FontWeights.SemiBold;
        return text;
    }
    static Button ActionButton(string text,bool primary=false){
        var btn=new Button{Content=text,MinWidth=72};
        if(primary){btn.Background=Green;btn.Foreground=Brushes.White;btn.BorderBrush=Green;}
        return btn;
    }
    static ComboBox Choice(string name){
        var c=new ComboBox{MinHeight=32,MaxDropDownHeight=420,Padding=new Thickness(8,5,8,5),
            VerticalContentAlignment=VerticalAlignment.Center,Background=Brushes.White,
            BorderBrush=Hairline,Foreground=BodyInk,IsTextSearchEnabled=true};
        AutomationProperties.SetName(c,name);
        return c;
    }
    static TextBox Input(string name,string initial){
        var t=new TextBox{Text=initial,MinHeight=32,VerticalContentAlignment=VerticalAlignment.Center,
               BorderBrush=new SolidColorBrush(Color.FromRgb(177,198,205)),Padding=new Thickness(8,4,8,4),
               Background=Brushes.White,Foreground=BodyInk,MaxLength=4096};
        AutomationProperties.SetName(t,name);return t;
    }
    static Border Pane(UIElement child,Brush bg,double x,double y){
        return new Border{Background=bg,Padding=new Thickness(x,y,x,y),Child=child};
    }
    static void Docked(DockPanel parent,UIElement child,Dock where){
        DockPanel.SetDock(child,where);parent.Children.Add(child);
    }
    static Grid Line(string label,UIElement input,string help=""){
        var box=new Grid{Margin=new Thickness(0,0,0,12)};
        box.ColumnDefinitions.Add(new ColumnDefinition{Width=new GridLength(218)});
        box.ColumnDefinitions.Add(new ColumnDefinition());
        var head=TextLine(label,13,BodyInk,true);
        head.Margin=new Thickness(0,5,15,0);head.VerticalAlignment=VerticalAlignment.Top;
        var stack=new StackPanel();Grid.SetColumn(stack,1);stack.Children.Add(input);
        if(!String.IsNullOrWhiteSpace(help)){
            var tip=TextLine(help,12,Quiet);tip.Margin=new Thickness(1,3,0,0);stack.Children.Add(tip);
        }
        box.Children.Add(head);box.Children.Add(stack);return box;
    }
    Window Dialog(Window owner,string name,double width,double height,bool proof){
        var d=new Window{Title=name+"  ·  Peptide Studio",FontSize=13,FontFamily=window.FontFamily,
            Width=Math.Min(width,SystemParameters.WorkArea.Width-28),Height=Math.Min(height,Math.Min(SystemParameters.WorkArea.Height-24,window.Height-22)),
            MinWidth=Math.Min(675,SystemParameters.WorkArea.Width-28),MinHeight=Math.Min(495,SystemParameters.WorkArea.Height-18),
            Foreground=BodyInk,Background=Brushes.White,WindowStartupLocation=WindowStartupLocation.CenterOwner,
            UseLayoutRounding=true,SnapsToDevicePixels=true,ShowInTaskbar=false};
        if(!proof)d.Owner=owner;
        d.Resources.MergedDictionaries.Add(window.Resources);
        TextOptions.SetTextFormattingMode(d,TextFormattingMode.Display);
        return d;
    }

    class TaskForm {
        const string Browse="Browse Peptide Database…";
        const string Import="Open local PDB file…";
        readonly Scheduler app;
        readonly WorkItem old;
        readonly bool edit;
        public Window dialog;
        public string Id;
        readonly ComboBox types=Choice("Select task type");
        readonly ComboBox presets=Choice("Parameter preset");
        readonly ComboBox target=Choice("Compute on");
        readonly DeviceInfo[] devices;
        readonly string[] models;
        readonly Dictionary<string,string> structures,repaired;
        readonly bool adapted;
        readonly TextBox taskName=Input("Task name","");
        readonly CheckBox hold=new CheckBox{Content="Hold until I release it",Foreground=BodyInk,VerticalAlignment=VerticalAlignment.Center};
        readonly Button save;
        readonly StackPanel intro=new StackPanel();
        readonly StackPanel fields=new StackPanel();
        readonly TextBlock desc=TextLine("",13,Quiet);
        readonly TextBlock feedback=TextLine("",12,Quiet);
        readonly ScrollViewer scroll=new ScrollViewer{VerticalScrollBarVisibility=ScrollBarVisibility.Auto,HorizontalScrollBarVisibility=ScrollBarVisibility.Disabled};
        readonly Dictionary<string,Control> controls=new Dictionary<string,Control>();
        readonly Dictionary<string,Grid> rows=new Dictionary<string,Grid>();
        readonly List<string> recent=new List<string>();
        Grid presetRow,nameRow,targetRow;
        string routeKey="";
        bool choosing;
        Spec spec;
        bool loading,committing;
        public TaskForm(Scheduler app,Reply data,WorkItem old,bool edit,bool proof){
            this.app=app;this.old=old;this.edit=edit;
            devices=data.devices??new DeviceInfo[0];
            models=data.models??new string[0];adapted=data.adapted;
            structures=data.structures??new Dictionary<string,string>();
            repaired=data.repairedModels??new Dictionary<string,string>();
            recent.AddRange(data.recent??new string[0]);
            string caption=edit?"Edit task":old==null?"Add task":adapted?"New task from template":"Repeat task";
            dialog=app.Dialog(app.window,caption,775,800,proof);
            var frame=new DockPanel{Background=Brushes.White};dialog.Content=frame;
            var top=new DockPanel();
            Docked(top,TextLine("PEPTIDE STUDIO     /     QUEUE",11,Accent,true),Dock.Right);
            top.Children.Add(TextLine(caption,22,Brushes.White,true));
            Docked(frame,Pane(top,Dark,23,13),Dock.Top);
            var footer=new StackPanel();
            var actions=new DockPanel();
            save=ActionButton(edit?"Save changes":"Add to queue",true);
            save.IsEnabled=false;save.MinWidth=129;save.Click+=delegate{Submit();};
            Docked(actions,save,Dock.Right);
            var cancel=ActionButton("Cancel");cancel.IsCancel=true;cancel.Margin=new Thickness(0,0,9,0);
            Docked(actions,cancel,Dock.Right);
            hold.IsChecked=edit&&old.state=="Held";
            actions.Children.Add(hold);
            feedback.Margin=new Thickness(0,0,0,10);
            footer.Children.Add(feedback);footer.Children.Add(actions);
            Docked(frame,Pane(footer,Soft,23,13),Dock.Bottom);
            var body=new StackPanel{Margin=new Thickness(23,18,23,6)};
            scroll.Content=body;frame.Children.Add(scroll);
            types.Items.Add("Select task type");
            foreach(var s in data.types.OrderBy(s=>Rank(s))){
                var item=new ComboBoxItem{Tag=s,Padding=new Thickness(6,5,8,5),ToolTip=s.description};
                var row=new DockPanel();
                if(s.Group!=s.title){
                    var group=TextLine(s.Group,11,Quiet);
                    Docked(row,group,Dock.Right);
                    item.Selected+=delegate{group.Visibility=Visibility.Collapsed;};
                    item.Unselected+=delegate{group.Visibility=Visibility.Visible;};
                }
                var title=TextLine(s.title,13,BodyInk,true);title.Margin=new Thickness(0,0,16,0);
                row.Children.Add(title);item.Content=row;item.HorizontalContentAlignment=HorizontalAlignment.Stretch;
                TextSearch.SetText(item,s.title);
                AutomationProperties.SetName(item,s.title);types.Items.Add(item);
            }
            types.SelectedIndex=0;
            if(!String.IsNullOrEmpty(data.protocol)){
                body.Children.Add(Line("Task type",TextLine(data.types[0].title,14,BodyInk,true)));
                body.Children.Add(Line("Saved procedure",TextLine(data.protocol,13,Green,true)));
            }else body.Children.Add(Line("Task type",types));
            if(adapted){
                var hint=Pane(TextLine("Compatible settings were copied. Choose the new inputs and check the settings before adding the task.",12,Green),Soft,12,8);
                hint.Margin=new Thickness(0,0,0,12);body.Children.Add(hint);
            }
            desc.Margin=new Thickness(0,0,0,15);body.Children.Add(desc);
            presetRow=Line("Parameter preset",presets);body.Children.Add(presetRow);
            nameRow=Line("Task name",taskName);body.Children.Add(nameRow);
            targetRow=Line("Compute on",target);body.Children.Add(targetRow);
            target.SelectionChanged+=delegate{if(!choosing)Update();};
            body.Children.Add(fields);
            body.Children.Add(intro);
            intro.Margin=new Thickness(0,4,0,0);
            foreach(string group in new[]{"Preparation","Simulation","Design","Docking","Analysis","Visualization"}){
                var entries=data.types.Where(s=>s.Group==group).ToList();
                if(!entries.Any())continue;
                var shortcuts=new WrapPanel();
                foreach(var s in entries){
                    var button=ActionButton(s.title);button.Margin=new Thickness(0,0,7,6);
                    button.Padding=new Thickness(10,0,10,0);button.Height=30;
                    button.ToolTip=s.description;button.Click+=delegate{SetType(s.id);};
                    shortcuts.Children.Add(button);
                }
                var row=Line(group,shortcuts);
                row.ColumnDefinitions[0].Width=new GridLength(122);row.Margin=new Thickness(0,0,0,6);
                intro.Children.Add(row);
            }
            if(old==null){
                var link=ActionButton("Task history");link.Margin=new Thickness(0,0,12,0);
                link.Click+=delegate{dialog.Close();app.history.IsChecked=true;};
                var reuse=new DockPanel();
                Docked(reuse,link,Dock.Left);
                reuse.Children.Add(TextLine("Review a previous run or reuse its settings for a new structure.",12,Quiet));
                intro.Children.Add(Pane(reuse,Soft,12,10));
            }
            types.SelectionChanged+=delegate{SelectType();};
            presets.SelectionChanged+=delegate{
                if(loading||spec==null)return;
                var preset=presets.SelectedItem as Preset;
                if(old==null&&(taskName.Text==spec.title||spec.presets!=null&&spec.presets.Any(x=>x.name==taskName.Text)))
                    taskName.Text=preset==null?spec.title:preset.name;
                Build(preset!=null?preset.values:presets.SelectedIndex>0&&old!=null?old.@params:null);
            };
            dialog.Closing+=(o,e)=>{if(committing)e.Cancel=true;};
            if(old==null)SelectType();
            else SetType(old.kind);
            dialog.Loaded+=delegate{if(types.IsVisible)types.Focus();else taskName.Focus();};
        }
        static int Rank(Spec s){
            if(s.id=="md_dynamics")return 0;
            if(s.id=="dock_vina")return 1;
            if(s.id=="inspect")return 2;
            if(s.Group=="Preparation")return 3;
            if(s.id=="md_benchmark")return 4;
            if(s.Group=="Design")return 5;
            if(s.Group=="Docking")return 6;
            if(s.Group=="Analysis")return 7;
            return 8;
        }
        public void SetType(string id){
            types.SelectedItem=types.Items.OfType<ComboBoxItem>().First(x=>((Spec)x.Tag).id==id);
        }
        void SelectType(){
            var chosen=types.SelectedItem as ComboBoxItem;
            spec=chosen==null?null:chosen.Tag as Spec;
            save.IsEnabled=spec!=null;hold.IsEnabled=spec!=null;
            hold.Visibility=Visibility.Visible;
            save.Content=edit?"Save changes":"Add to queue";
            intro.Visibility=spec==null?Visibility.Visible:Visibility.Collapsed;
            nameRow.Visibility=spec==null?Visibility.Collapsed:Visibility.Visible;
            targetRow.Visibility=nameRow.Visibility;
            routeKey="";
            presetRow.Visibility=spec!=null&&spec.presets!=null&&spec.presets.Length>0?Visibility.Visible:Visibility.Collapsed;
            fields.Children.Clear();
            scroll.ScrollToTop();
            if(spec==null){
                desc.Text="Select a task above or choose one below to configure its inputs.";
                feedback.Text="Choose a task to get started.";return;
            }
            desc.Text=spec.description;
            bool copy=old!=null&&old.kind==spec.id;
            taskName.Text=copy?old.name+(edit||adapted?"":" · copy"):spec.title;
            loading=true;
            presets.Items.Clear();presets.Items.Add("Default settings");
            if(spec.presets!=null)foreach(var p in spec.presets)presets.Items.Add(p);
            if(copy){presets.Items.Add(adapted?"Transferred settings":"Saved task settings");presets.SelectedIndex=presets.Items.Count-1;}
            else presets.SelectedIndex=0;
            loading=false;
            Build(copy?old.@params:null);
        }
        public void SelectPreset(int index){presets.SelectedIndex=index;}
        public bool Show(){return dialog.ShowDialog()==true;}

        class Protein {
            public string value;
            public string label;
            public override string ToString(){
                if(!String.IsNullOrEmpty(label))return label;
                if(value=="")return "Select a peptide or protein…";
                if(value.EndsWith(".pdb",StringComparison.OrdinalIgnoreCase)){
                    string name=Path.GetFileNameWithoutExtension(value);
                    if(name.Length>13&&name[name.Length-13]=='-')name=name.Substring(0,name.Length-13);
                    return name+"   ·   PDB structure";
                }
                return value;
            }
        }
        void Build(Dictionary<string,object> patch){
            loading=true;controls.Clear();rows.Clear();fields.Children.Clear();
            var h=TextLine("Parameters",16,BodyInk,true);
            h.Margin=new Thickness(0,2,0,12);
            fields.Children.Add(new Border{BorderThickness=new Thickness(0,1,0,0),BorderBrush=Hairline,Padding=new Thickness(0,9,0,0),Child=h});
            foreach(var f in spec.fields){
                var v=patch!=null&&patch.ContainsKey(f.key)?patch[f.key]:f.@default;
                string value=Convert.ToString(v);
                UIElement cell;
                string help=f.help??"";
                if(f.kind=="choice"||f.kind=="peptide"){
                    var c=Choice(f.label);
                    controls[f.key]=c;
                    if(f.kind=="peptide"){
                        var savedModels=f.models?models:new string[0];
                        var structuresForField=f.allowPdb&&!f.models&&!spec.id.StartsWith("md_")&&!spec.id.Equals("inspect")
                            ?structures.Keys.ToArray():new string[0];
                        var options=(value==""?new[]{""}:new string[0])
                            .Concat(recent.Where(x=>savedModels.Contains(x)||f.options.Contains(x)||f.allowPdb&&File.Exists(x)))
                            .Concat(f.options).Concat(savedModels).Concat(structuresForField).Concat(new[]{value}).Distinct();
                        foreach(string opt in options){
                            var item=new Protein{value=opt,label=structures.ContainsKey(opt)?structures[opt]:null};
                            c.Items.Add(item);
                            if(opt==value)c.SelectedItem=item;
                        }
                        if(f.allowPdb){
                            c.Items.Add(new Separator());
                            c.Items.Add(new ComboBoxItem{Content=Browse,Foreground=Green,FontWeight=FontWeights.SemiBold});
                            c.Items.Add(new ComboBoxItem{Content=Import,Foreground=Green});
                        }
                        c.SelectionChanged+=(o,e)=>{
                            if(loading)return;
                            var special=c.SelectedItem as ComboBoxItem;
                            if(special==null){Update();return;}
                            loading=true;
                            c.SelectedItem=e.RemovedItems.Count>0?e.RemovedItems[0]:c.Items[0];
                            loading=false;
                            c.IsDropDownOpen=false;
                            dialog.Dispatcher.BeginInvoke(new Action(()=>PickStructure(c,special.Content.ToString()==Browse)));
                        };
                    }else{
                        c.ItemsSource=f.options;c.SelectedItem=value;
                        c.SelectionChanged+=delegate{Update();};
                    }
                    if(f.kind=="peptide"&&f.allowPdb){
                        var strip=new DockPanel();
                        var pdb=ActionButton("Browse database…");
                        pdb.ToolTip="Browse Peptide Database";
                        pdb.Margin=new Thickness(7,0,0,0);
                        pdb.Click+=delegate{PickStructure(c,true);};
                        Docked(strip,pdb,Dock.Right);strip.Children.Add(c);
                        cell=strip;
                    }else cell=c;
                }else if(f.kind=="bool"){
                    var check=new CheckBox{Content="Enabled",IsChecked=Convert.ToBoolean(v),Foreground=BodyInk,
                          VerticalContentAlignment=VerticalAlignment.Center,MinHeight=30};
                    AutomationProperties.SetName(check,f.label);
                    check.Click+=delegate{Update();};
                    controls[f.key]=check;cell=check;
                }else{
                    var input=Input(f.label,value);
                    controls[f.key]=input;cell=input;
                    if(f.min!=null&&f.max!=null){
                        input.ToolTip="Range   "+f.min+" – "+f.max;
                        AutomationProperties.SetHelpText(input,input.ToolTip.ToString());
                    }
                    if(f.kind=="folder"||f.kind=="file"){
                        var strip=new DockPanel();var browse=ActionButton("Browse…");
                        browse.Margin=new Thickness(7,0,0,0);
                        browse.Click+=delegate{PickFile(f,input);};
                        Docked(strip,browse,Dock.Right);strip.Children.Add(input);cell=strip;
                        if(f.kind=="folder"&&app.current!=null&&app.current.queue!=null){
                            var previous=app.current.queue.items.Where(x=>x.state=="Complete"&&Directory.Exists(x.folder)&&
                                (f.key=="library"?Directory.Exists(Path.Combine(x.folder,"ready")):
                                 f.key=="previous"?x.kind=="md_prepare"||x.kind=="md_dynamics":
                                 (f.key=="folder"||f.key=="second_folder")&&x.kind=="md_dynamics")).OrderByDescending(x=>x.updated).Take(20);
                            if(previous.Any()){
                                var saved=new StackPanel();
                                saved.Children.Add(strip);
                                var outChoice=Choice("Use a prior output folder");outChoice.Margin=new Thickness(0,5,0,0);
                                outChoice.Items.Add("Use a previous task’s output…");
                                foreach(var w in previous)outChoice.Items.Add(new ComboBoxItem{Tag=f.key=="library"?Path.Combine(w.folder,"ready"):w.folder,Content=w.name+"   ·   "+w.stamp,ToolTip=w.folder});
                                outChoice.SelectedIndex=0;
                                outChoice.SelectionChanged+=delegate{
                                    var item=outChoice.SelectedItem as ComboBoxItem;
                                    if(item!=null)input.Text=item.Tag.ToString();
                                };
                                saved.Children.Add(outChoice);cell=saved;
                            }
                        }
                    }
                }
                rows[f.key]=Line(f.label,cell,help);fields.Children.Add(rows[f.key]);
            }
            loading=false;Update();scroll.ScrollToTop();
        }

        void PickFile(Field f,TextBox input){
            if(f.kind=="folder"){
                using(var picker=new System.Windows.Forms.FolderBrowserDialog()){
                    picker.Description=f.label;
                    picker.SelectedPath=Directory.Exists(input.Text)?input.Text:Path.Combine(Root,@"runs\studio-queue\jobs");
                    picker.ShowNewFolderButton=false;
                    if(picker.ShowDialog()==System.Windows.Forms.DialogResult.OK)input.Text=picker.SelectedPath;
                }
            }else{
                var file=new Microsoft.Win32.OpenFileDialog{Title=f.label,CheckFileExists=true,
                         Filter=f.label.ToLowerInvariant().Contains("pdbqt")?"Prepared molecule (*.pdbqt)|*.pdbqt":"All files (*.*)|*.*"};
                if(file.ShowDialog(dialog)==true)input.Text=file.FileName;
            }
        }

        string ResolveModel(string path){
            if(!spec.id.StartsWith("md_")||!path.EndsWith(".pdb",StringComparison.OrdinalIgnoreCase))return path;
            string key=Path.GetFileNameWithoutExtension(path).Split('-').Last().ToLowerInvariant();
            string model;
            if(!repaired.TryGetValue(key,out model))return path;
            return MessageBox.Show(dialog,"This structure exceeds the internal repair limit. Use the prepared model "+model+" instead?",
                Product,MessageBoxButton.YesNo,MessageBoxImage.Question,MessageBoxResult.No)==MessageBoxResult.Yes?model:null;
        }
        static string DesignerExplorer(){
            var root=Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),@"Programs\Peptide Studio Designer");
            if(!Directory.Exists(root))return null;
            return Directory.GetDirectories(root)
                .Where(d=>{Version v;return Version.TryParse(Path.GetFileName(d),out v)&&v>=new Version(0,23,0);})
                .OrderByDescending(d=>new Version(Path.GetFileName(d)))
                .Select(d=>Path.Combine(d,"Peptide Studio - Designer.exe")).FirstOrDefault(File.Exists);
        }
        async Task<string> PickWithDesigner(string exe){
            var baseDir=Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.ApplicationData),@"Peptide Studio Designer\picks");
            Directory.CreateDirectory(baseDir);
            var id=Guid.NewGuid().ToString("N");
            var pending=Path.Combine(baseDir,id+".ready");
            var response=Path.Combine(baseDir,id+".txt");
            dialog.IsEnabled=false;
            try{
                File.WriteAllText(pending,"PDB");
                feedback.Text="Choose a structure in Designer. Close the explorer to cancel.";
                using(var child=System.Diagnostics.Process.Start(new System.Diagnostics.ProcessStartInfo(exe,"--studio-pick="+id){
                    UseShellExecute=false,WorkingDirectory=Path.GetDirectoryName(exe)})){}
                for(int i=0;i<2400&&dialog.IsVisible;i++){
                    if(File.Exists(response)){
                        var code=File.ReadAllText(response);
                        if(code=="cancel")return null;
                        if(!System.Text.RegularExpressions.Regex.IsMatch(code,@"\A(?:[1-9][A-Z0-9]{3}|PDB_[A-Z0-9]{8})\z"))
                            throw new IOException("Invalid structure selection.");
                        feedback.Text="Downloading "+code+" to the Scheduler cache…";
                        var answer=await Task.Run(()=>Call(new{action="fetch",code=code}));
                        return answer.path;
                    }
                    await Task.Delay(250);
                }
                throw new IOException("Selection expired. Reopen Browse Peptide Database.");
            }finally{
                dialog.IsEnabled=true;dialog.Activate();feedback.Text="";
                File.Delete(pending);File.Delete(response);
            }
        }
        async void PickStructure(ComboBox combo,bool online){
            try{
                string path;
                if(online){
                    var exe=DesignerExplorer();
                    if(exe!=null)path=await PickWithDesigner(exe);
                    else{
                        var browser=new ProteinBrowser(app,dialog,false);
                        if(browser.dialog.ShowDialog()!=true)return;
                        path=browser.PathChosen;
                    }
                }else{
                    var picker=new Microsoft.Win32.OpenFileDialog{CheckFileExists=true,Title="Select a protein",Filter="Protein structure (*.pdb)|*.pdb"};
                    if(picker.ShowDialog(dialog)!=true)return;
                    string file=picker.FileName;
                    dialog.IsEnabled=false;
                    var answer=await Task.Run(()=>Call(new{action="import",path=file}));
                    path=answer.path;
                }
                if(path==null)return;
                path=ResolveModel(path);if(path==null)return;
                recent.Remove(path);recent.Insert(0,path);
                var item=combo.Items.OfType<Protein>().FirstOrDefault(x=>x.value==path);
                if(item==null){item=new Protein{value=path};combo.Items.Insert(0,item);}
                combo.SelectedItem=item;Update();
            }catch(Exception ex){MessageBox.Show(dialog,ex.Message,Product);}
            finally{dialog.IsEnabled=true;}
        }

        object ReadField(string key){
            var c=controls[key];
            if(c is ComboBox){
                var v=((ComboBox)c).SelectedItem;
                return v is Protein?((Protein)v).value:Convert.ToString(v);
            }
            if(c is TextBox)return ((TextBox)c).Text;
            return ((CheckBox)c).IsChecked==true;
        }
        bool Visible(Field f){
            if(f.when==null)return true;
            foreach(var term in f.when){
                if(rows[term.Key].Visibility!=Visibility.Visible)return false;
                string val=Convert.ToString(ReadField(term.Key));
                var names=term.Value as IEnumerable;
                if(Convert.ToString(term.Value)=="__pdb__"){
                    if(!val.EndsWith(".pdb",StringComparison.OrdinalIgnoreCase))return false;
                }else if(term.Value is string||names==null){
                    if(val!=Convert.ToString(term.Value))return false;
                }else if(!names.Cast<object>().Any(x=>val==Convert.ToString(x)))return false;
            }
            return true;
        }
        public string Target {
            get{var item=target.SelectedItem as ComboBoxItem;return item==null?"":Convert.ToString(item.Tag);}
        }
        void Placement(){
            bool gpu=spec.resource=="gpu"&&Convert.ToString(ReadField("platform"))=="CUDA";
            string key=spec.id+gpu;
            if(routeKey!=key){
                string prefer=routeKey!=""?Target:old!=null&&old.kind==spec.id?old.target:"";
                routeKey=key;
                choosing=true;target.Items.Clear();
                var options=devices.Where(d=>d.types.Contains(spec.id)).ToArray();
                if(options.Length>1&&options.Any(d=>d.auto))
                    target.Items.Add(new ComboBoxItem{Tag="auto",Content="Automatic   ·   Next available "+(gpu?"GPU":"CPU")});
                foreach(var d in options){
                    string busy=gpu&&!String.IsNullOrWhiteSpace(d.reserved)?"   ·   Reserved":"";
                    string title=d.name+"   ·   "+(gpu?d.gpu:"CPU")+busy+(d.idleOnly?"   ·   Idle only":"");
                    target.Items.Add(new ComboBoxItem{Tag=d.id,Content=title,ToolTip=busy==""?d.info:d.reserved});
                }
                var entries=target.Items.OfType<ComboBoxItem>();
                target.SelectedItem=entries.FirstOrDefault(i=>(string)i.Tag==prefer)??
                    entries.FirstOrDefault(i=>(string)i.Tag==(gpu?"auto":"local"))??entries.FirstOrDefault();
                choosing=false;
            }
            var chosen=devices.FirstOrDefault(d=>d.id==Target);
            save.Content=edit?"Save changes":"Add to queue";
            if(chosen==null)feedback.Text="Automatic uses eligible computers as they become available. Each task stays on one computer.";
            else if(gpu&&!String.IsNullOrEmpty(chosen.reserved))feedback.Text=chosen.reserved;
            else feedback.Text=(chosen.idleOnly?"Waits for "+chosen.minutes+" idle minutes. ":"")+"Results are saved in a separate task folder on this laptop.";
        }
        void Update(){
            if(loading||spec==null)return;
            foreach(var f in spec.fields)rows[f.key].Visibility=Visible(f)?Visibility.Visible:Visibility.Collapsed;
            feedback.Foreground=Quiet;
            Placement();
            if(controls.ContainsKey("peptide")){
                string path=Convert.ToString(ReadField("peptide"));
                if(path.EndsWith(".pdb",StringComparison.OrdinalIgnoreCase)){
                    if(spec.id=="dock_vina"||spec.id=="dock_search")feedback.Text="Imported protein. Set the box center and size in this structure’s coordinates before docking.";
                    if(spec.id.StartsWith("md_"))feedback.Text="Imported PDB. Choose a resolved protein chain with up to 12 missing internal residues.";
                }
            }
        }
        public Dictionary<string,object> Values(){
            return spec.fields.Where(x=>rows[x.key].Visibility==Visibility.Visible).ToDictionary(f=>f.key,f=>ReadField(f.key));
        }
        async void Submit(){
            if(spec==null||committing)return;
            if(spec.id.StartsWith("md_")){
                string value=Convert.ToString(ReadField("peptide"));
                string model=ResolveModel(value);if(model==null)return;
                if(model!=value){
                    var c=(ComboBox)controls["peptide"];
                    c.SelectedItem=c.Items.OfType<Protein>().First(x=>x.value==model);
                }
            }
            var request=new{action="submit",kind=spec.id,name=taskName.Text,target=Target,hold=hold.IsChecked==true,edit=edit?old.id:"",@params=Values()};
            committing=true;dialog.IsEnabled=false;
            try{
                var result=await Task.Run(()=>Call(request));
                Id=result.id;committing=false;
                if(!String.IsNullOrEmpty(result.warning))MessageBox.Show(dialog,result.warning,Product);
                dialog.DialogResult=true;
            }catch(Exception ex){
                feedback.Foreground=Warning;feedback.Text=ex.Message;feedback.ToolTip=ex.Message;
            }finally{committing=false;dialog.IsEnabled=true;}
        }
    }



    class ProteinBrowser {
        public Window dialog;
        public string PathChosen;
        TextBox query=Input("Protein name, gene or PDB ID","");
        ListBox results=new ListBox{BorderBrush=Hairline,BorderThickness=new Thickness(1)};
        TextBlock status=TextLine("Discover structures in the teaching collection.",12,Quiet);
        Button search=ActionButton("Search",true),online=ActionButton("Search RCSB");
        Button previous=ActionButton("Previous"),next=ActionButton("Next"),choose=ActionButton("Use structure",true);
        Button load=ActionButton("Load preview"),left=ActionButton("Turn left"),right=ActionButton("Turn right");
        ComboBox source=Choice("Molecule source"),family=Choice("Molecule type"),method=Choice("Method"),
            chains=Choice("Polymer chains"),resolution=Choice("Resolution"),sort=Choice("Sort by");
        StackPanel details=new StackPanel{Margin=new Thickness(14,0,8,10)};
        ScrollViewer scroll;
        TextBlock caption=TextLine("",12,Quiet);
        Image image=new Image{Stretch=Stretch.Uniform,MaxHeight=222};
        UIElement familyField;
        WrapPanel controls=new WrapPanel();
        StackPanel header=new StackPanel();
        Reply trace;
        int start,total,requestId,previewId;
        bool working,resetting;
        double angle;
        bool Suggested{get{return source.SelectedIndex==0;}}
        static readonly Brush[] colors={Green,ColorBrush(168,79,36),ColorBrush(90,93,162),
            ColorBrush(44,101,141),ColorBrush(142,60,101),ColorBrush(113,115,34)};
        static void Options(ComboBox field,params string[] options){
            foreach(var value in options)field.Items.Add(value);
            field.SelectedIndex=0;
        }
        static StackPanel Control(string label,ComboBox field){
            var group=new StackPanel{Margin=new Thickness(0,0,6,0)};
            var title=TextLine(label,12,Quiet,true);
            title.Margin=new Thickness(0,0,0,5);
            group.Children.Add(title);
            group.Children.Add(field);
            return group;
        }
        public ProteinBrowser(Scheduler app,Window owner,bool proof){
            dialog=app.Dialog(owner,"Browse Peptide Database",958,777,proof);
            var frame=new DockPanel{Background=Brushes.White};dialog.Content=frame;
            var top=new DockPanel();Docked(top,TextLine("PROTEIN DATA BANK",11,Accent,true),Dock.Right);
            top.Children.Add(TextLine("Browse Peptide Database",21,Brushes.White,true));
            Docked(frame,Pane(top,Dark,20,12),Dock.Top);
            Options(source,"Suggested molecules","RCSB archive · online");
            Options(family,"All types","Peptide","Protein","Antibody","Kinase");
            Options(method,"All methods","X-ray","Solution NMR","Electron microscopy");
            Options(chains,"Any count","One","Two or more");
            Options(resolution,"Any","≤ 1.5 Å","≤ 2 Å","≤ 2.5 Å","≤ 3 Å","≤ 4 Å");
            Options(sort,"Default order","Resolution ↑");
            query.MaxLength=150;
            var head=new DockPanel();
            source.Margin=new Thickness(0,0,8,0);Docked(head,source,Dock.Left);
            search.Margin=online.Margin=new Thickness(8,0,0,0);
            Docked(head,online,Dock.Right);Docked(head,search,Dock.Right);head.Children.Add(query);
            header.Children.Add(TextLine("Protein name, gene or PDB ID",13,BodyInk,true));
            head.Margin=new Thickness(0,4,0,9);header.Children.Add(head);
            var filters=new Grid();
            for(int k=0;k<5;k++)filters.ColumnDefinitions.Add(new ColumnDefinition());
            filters.ColumnDefinitions.Add(new ColumnDefinition{Width=GridLength.Auto});
            var reset=ActionButton("Reset");
            reset.VerticalAlignment=VerticalAlignment.Bottom;
            familyField=Control("Molecule",family);
            foreach(var elem in new UIElement[]{familyField,Control("Method",method),Control("Polymer chains",chains),
                Control("Resolution",resolution),Control("Sort by",sort),reset}){
                Grid.SetColumn(elem,filters.Children.Count);filters.Children.Add(elem);
            }
            header.Children.Add(filters);status.Margin=new Thickness(0,8,0,0);header.Children.Add(status);
            Docked(frame,Pane(header,Brushes.White,20,11),Dock.Top);
            var actions=new DockPanel();
            var close=ActionButton("Cancel");close.IsCancel=true;close.Margin=new Thickness(0,0,9,0);
            Docked(actions,choose,Dock.Right);Docked(actions,close,Dock.Right);
            previous.Margin=new Thickness(0,0,8,0);
            Docked(actions,previous,Dock.Left);Docked(actions,next,Dock.Left);
            actions.Children.Add(new Border());
            Docked(frame,Pane(actions,Soft,20,11),Dock.Bottom);
            var panel=new Grid{Margin=new Thickness(20,0,12,12)};
            panel.ColumnDefinitions.Add(new ColumnDefinition{Width=new GridLength(1.1,GridUnitType.Star)});
            panel.ColumnDefinitions.Add(new ColumnDefinition());
            ScrollViewer.SetHorizontalScrollBarVisibility(results,ScrollBarVisibility.Disabled);
            results.HorizontalContentAlignment=HorizontalAlignment.Stretch;
            scroll=new ScrollViewer{VerticalScrollBarVisibility=ScrollBarVisibility.Auto,Content=details};
            AutomationProperties.SetName(scroll,"Selected molecule details");
            Grid.SetColumn(scroll,1);panel.Children.Add(results);panel.Children.Add(scroll);frame.Children.Add(panel);
            AutomationProperties.SetName(results,"PDB search results");
            results.SelectionChanged+=delegate{ShowSelection();Buttons();};
            results.MouseDoubleClick+=delegate{if(choose.IsEnabled)Fetch();};
            results.KeyDown+=(o,e)=>{if(e.Key==Key.Enter&&choose.IsEnabled){Fetch();e.Handled=true;}};
            search.Click+=delegate{Find(0);};previous.Click+=delegate{Find(start-15);};next.Click+=delegate{Find(start+15);};
            online.Click+=delegate{source.SelectedIndex=1;Find(0);};
            reset.Click+=delegate{
                resetting=true;
                foreach(var field in new[]{source,family,method,chains,resolution,sort})field.SelectedIndex=0;
                query.Text="";resetting=false;
                query.Focus();Find(0);
            };
            query.KeyDown+=(o,e)=>{
                if(e.Key==Key.Enter){Find(0);e.Handled=true;}
                if(e.Key==Key.Down&&results.SelectedItem!=null){((ListBoxItem)results.SelectedItem).Focus();e.Handled=true;}
            };
            foreach(var field in new[]{source,family,method,chains,resolution,sort})
                field.SelectionChanged+=delegate{if(!resetting){Clear();if(Suggested)Find(0);}};
            query.TextChanged+=delegate{if(!resetting)Clear();};
            choose.Click+=delegate{Fetch();};
            load.Click+=delegate{Preview(Pick());};
            left.Click+=delegate{angle-=Math.PI/6;Render();};
            right.Click+=delegate{angle+=Math.PI/6;Render();};
            dialog.Loaded+=delegate{query.Focus();if(!proof)Find(0);};
            Buttons();
        }
        Hit Pick(){var item=results.SelectedItem as ListBoxItem;return item==null?null:item.Tag as Hit;}
        void Clear(){
            requestId++;working=false;start=total=0;
            results.Items.Clear();details.Children.Clear();
            status.Foreground=Quiet;
            status.Text=Suggested?"Search this collection or send the query to RCSB.":"Select Search to send terms and filters to the RCSB archive.";
            Buttons();
        }
        void Buttons(){
            previous.Visibility=next.Visibility=total<=15?Visibility.Collapsed:Visibility.Visible;
            previous.IsEnabled=!working&&start>0;next.IsEnabled=!working&&start+15<total;
            choose.IsEnabled=!working&&Pick()!=null&&Pick().protein;
            search.IsEnabled=online.IsEnabled=results.IsEnabled=!working;
            online.Visibility=Suggested?Visibility.Visible:Visibility.Collapsed;
            familyField.IsEnabled=Suggested;
        }
        void AddText(string value,bool heading){
            var field=TextLine(value,heading?14:13,heading?Green:BodyInk,heading);
            field.Margin=new Thickness(0,4,0,5);
            details.Children.Add(field);
        }
        void ShowSelection(){
            previewId++;
            details.Children.Clear();
            var hit=Pick();trace=null;
            if(hit==null)return;
            AddText(hit.code+" · "+hit.detail,true);AddText(hit.title,false);
            image.Source=null;
            image.Visibility=left.Visibility=right.Visibility=Visibility.Collapsed;
            caption.Text=hit.protein?"Load a trace from RCSB coordinates.":"No protein chains.";
            details.Children.Add(image);
            caption.Margin=new Thickness(0,5,0,5);details.Children.Add(caption);
            load.Visibility=hit.protein?Visibility.Visible:Visibility.Collapsed;
            load.IsEnabled=true;
            details.Children.Add(load);
            if(controls.Children.Count==0){
                left.Margin=new Thickness(0,0,5,0);controls.Children.Add(left);controls.Children.Add(right);
            }
            details.Children.Add(controls);
            if(!String.IsNullOrEmpty(hit.reason))AddText(hit.reason,false);
            if(!String.IsNullOrEmpty(hit.chains)){AddText("Protein chains · lengths",true);AddText(hit.chains,false);}
            if(!String.IsNullOrEmpty(hit.organisms)){AddText("Source organisms",true);AddText(hit.organisms,false);}
            if(!String.IsNullOrEmpty(hit.components)){AddText("Other components",true);AddText(hit.components,false);}
            AddText(hit.bundled?"Bundled example":"RCSB · downloaded on request",false);
            scroll.ScrollToHome();
            if(hit.bundled)Preview(hit);
        }

        async void Preview(Hit hit){
            if(hit==null)return;
            int id=++previewId;
            load.IsEnabled=false;
            caption.Text="Loading "+hit.code+" coordinates…";
            try {
                var data=await Task.Run(()=>Call(new{action="structurePreview",code=hit.code}));
                if(id!=previewId||hit!=Pick())return;
                trace=data;
                angle=0;
                Render();
                caption.Text=data.points.Length+" Cα positions · first model · chains "+String.Join(", ",data.legend);
                AutomationProperties.SetName(image,hit.code+" backbone preview, "+caption.Text);
                load.Visibility=Visibility.Collapsed;
                image.Visibility=left.Visibility=right.Visibility=Visibility.Visible;
            } catch(Exception ex) {
                if(id==previewId)caption.Text=ex.Message;
            } finally {if(id==previewId)load.IsEnabled=true;}
        }
        void Render(){
            if(trace==null)return;
            double cos=Math.Cos(angle),sin=Math.Sin(angle);
            var points=trace.points.Select(p=>new Point(p[0]*cos-p[2]*sin,-p[1])).ToArray();
            var depths=trace.points.Select(p=>p[2]*cos+p[0]*sin).ToArray();
            double x=points.Min(p=>p.X),y=points.Min(p=>p.Y);
            double w=points.Max(p=>p.X)-x,h=points.Max(p=>p.Y)-y;
            double scale=Math.Min(336/Math.Max(1,w),176/Math.Max(1,h));
            var plot=points.Select(p=>new Point(180+(p.X-x-w/2)*scale,100+(p.Y-y-h/2)*scale)).ToArray();
            double weight=Math.Max(1.4,Math.Min(7,66/Math.Sqrt(points.Length)));
            var pens=colors.Select(brush=>new Pen(brush,weight){StartLineCap=PenLineCap.Round,EndLineCap=PenLineCap.Round}).ToArray();
            var drawing=new DrawingGroup();
            using(var dc=drawing.Open()){
                dc.DrawRectangle(Soft,null,new Rect(0,0,360,200));
                foreach(var i in Enumerable.Range(0,points.Length).OrderBy(k=>depths[k])){
                    var p=trace.points[i];
                    var from=(p[4]>0&&i>0)?plot[i-1]:plot[i];
                    dc.DrawLine(pens[(int)p[3]%pens.Length],from,new Point(plot[i].X+0.01,plot[i].Y));
                }
            }
            drawing.Freeze();
            image.Source=new DrawingImage(drawing);
        }
        async void Find(int offset){
            if(working)return;
            var term=query.Text.Trim();
            if(!Suggested&&term.Length<2){
                status.Text="Enter at least two characters to search RCSB.";query.Focus();return;
            }
            var options=new{source=Suggested?"suggested":"archive",
                family=Suggested&&family.SelectedIndex>0?family.SelectedItem.ToString():"",
                method=new[]{"","xray","nmr","em"}[method.SelectedIndex],
                chains=new[]{"","single","multiple"}[chains.SelectedIndex],
                resolution=new[]{"","1.5","2","2.5","3","4"}[resolution.SelectedIndex],
                sort=sort.SelectedIndex==0?"":"resolution"};
            int id=++requestId;
            working=true;Buttons();
            status.Foreground=Quiet;
            status.Text=Suggested?"Finding suggestions…":"Searching RCSB…";
            try{
                var data=await Task.Run(()=>Call(new{action="search",query=term,start=offset,filters=options}));
                if(id!=requestId||!dialog.IsVisible)return;
                start=offset;PresentResults(data);
            }catch(Exception ex){
                if(id==requestId){status.Foreground=Warning;status.Text=ex.Message;}
            }finally{if(id==requestId){working=false;Buttons();}}
        }
        public void PresentResults(Reply data){
            results.Items.Clear();total=data.total;
            foreach(var hit in data.hits){
                var panel=new StackPanel{Margin=new Thickness(1,9,0,10)};
                var line=new DockPanel();var code=TextLine(hit.code,15,Green,true);code.Margin=new Thickness(0,0,15,0);
                Docked(line,code,Dock.Left);line.Children.Add(TextLine(hit.detail,12,Quiet));
                panel.Children.Add(line);
                var title=TextLine(hit.title,13,BodyInk);title.Margin=new Thickness(0,4,0,0);
                panel.Children.Add(title);
                var item=new ListBoxItem{Tag=hit,Content=panel};
                AutomationProperties.SetName(item,hit.ToString());results.Items.Add(item);
            }
            if(results.Items.Count>0){results.SelectedIndex=0;results.ScrollIntoView(results.SelectedItem);}
            status.Text=data.hits.Length==0?"No matches. Try fewer filters or search the full RCSB archive.":
                (start+1)+"–"+(start+data.hits.Length)+" of "+total.ToString("N0")+(Suggested?" suggestions  ·  Stored locally":" RCSB entries  ·  Preview downloads coordinates");
            Buttons();
        }
        async void Fetch(){
            var hit=Pick();if(working||hit==null||!hit.protein)return;
            working=true;header.IsEnabled=false;Buttons();status.Text="Checking "+hit.code+" coordinates…";
            try{
                var result=await Task.Run(()=>Call(new{action="fetch",code=hit.code}));
                if(!dialog.IsVisible)return;
                PathChosen=result.path;dialog.DialogResult=true;
            }catch(Exception ex){status.Foreground=Warning;status.Text=ex.Message;}
            finally{header.IsEnabled=true;working=false;Buttons();}
        }
    }
    static void RenderDialog(Window d,string file){
        var panel=(FrameworkElement)d.Content;d.Content=null;
        panel.Resources.MergedDictionaries.Add(d.Resources);
        TextElement.SetFontFamily(panel,d.FontFamily);TextElement.SetFontSize(panel,d.FontSize);
        TextElement.SetForeground(panel,d.Foreground);
        panel.UseLayoutRounding=true;TextOptions.SetTextFormattingMode(panel,TextFormattingMode.Display);
        int width=745,height=688;
        panel.Measure(new Size(width,height));panel.Arrange(new Rect(0,0,width,height));panel.UpdateLayout();
        var bmp=new RenderTargetBitmap(width,height,96,96,PixelFormats.Pbgra32);bmp.Render(panel);
        var png=new PngBitmapEncoder();png.Frames.Add(BitmapFrame.Create(bmp));
        using(var f=File.Create(Path.Combine(Bin,file+".png")))png.Save(f);
    }
    void ProofForm(){
        var data=Call(new{action="catalog"});
        RenderDialog(SettingsDialog(data,true),"settings");
        var proof=new TaskForm(this,data,null,false,true);
        var values=new Dictionary<string,object>();
        foreach(var s in data.types){
            proof.SetType(s.id);values[s.id]=proof.Values();
            if(String.IsNullOrEmpty(proof.Target))throw new InvalidOperationException("Missing assignment for "+s.title);
            if(s.presets!=null)for(int i=0;i<s.presets.Length;i++){
                proof.SelectPreset(i+1);values[s.id+"."+i]=proof.Values();
            }
        }
        File.WriteAllText(Path.Combine(Bin,"form-check.json"),Json.Serialize(values));
        foreach(var id in new[]{"add","md_dynamics","dock_vina","analysis_contacts","analysis_pocket"}){
            var form=new TaskForm(this,data,null,false,true);
            if(id!="add")form.SetType(id);
            RenderDialog(form.dialog,id);
        }
    }
}
