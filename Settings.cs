using System;
using System.Linq;
using System.Threading.Tasks;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Media;

public class DeviceInfo {
    public string id {get;set;}
    public string name {get;set;}
    public string gpu {get;set;}
    public string host {get;set;}
    public string os {get;set;}
    public string user {get;set;}
    public int port {get;set;}
    public bool auto {get;set;}
    public bool idleOnly {get;set;}
    public bool custom {get;set;}
    public bool available {get;set;}
    public int minutes {get;set;}
    public double idle {get;set;}
    public string reserved {get;set;}
    public string info {get;set;}
    public string idleStatus {get;set;}
    public string[] types {get;set;}
    public override string ToString(){return name+"    ·    "+gpu;}
}

public partial class Scheduler {
    bool openingSettings;
    async void OpenSettings(){
        if(openingSettings)return;
        openingSettings=true;
        try{
            var data=await Task.Run(()=>Call(new{action="deviceList"}));
            if(!closing)SettingsDialog(data,false).ShowDialog();
        }catch(Exception ex){
            if(!closing)MessageBox.Show(window,ex.Message,Product);
        }finally{
            openingSettings=false;
            if(!closing)Refresh();
        }
    }
    Window SettingsDialog(Reply data,bool proof){
        return new SettingsPanel(this,data,proof).dialog;
    }

    sealed class SettingsPanel {
        public readonly Window dialog;
        readonly StackPanel tabs=new StackPanel{Orientation=Orientation.Horizontal};
        readonly ScrollViewer body=new ScrollViewer{VerticalScrollBarVisibility=ScrollBarVisibility.Auto,
            HorizontalScrollBarVisibility=ScrollBarVisibility.Disabled};
        readonly TextBlock note=TextLine("",12,Quiet);
        readonly Button close=ActionButton("Close");
        readonly ComboBox devices=Choice("Connected device");
        readonly TextBlock address=TextLine("",13,BodyInk,true),connection=TextLine("",12,Quiet),
            reservation=TextLine("",12,Quiet),monitor=TextLine("",12,Quiet);
        readonly CheckBox automatic=Option("Allow automatic assignment"),idle=Option("Only run while idle");
        readonly TextBox minutes=Input("Idle time in minutes","5");
        readonly Button remove=ActionButton("Remove device");
        readonly TextBox label=Input("Device name",""),host=Input("SSH host",""),user=Input("SSH username",""),
            port=Input("SSH port","22"),fingerprint=Input("Host fingerprint",""),key=Input("SSH key path","");
        readonly ComboBox system=Choice("Operating system");
        readonly RadioButton first;
        bool working,changing;

        static CheckBox Option(string text){
            return new CheckBox{Content=text,Foreground=BodyInk,FontSize=13,FontWeight=FontWeights.SemiBold,
                MinHeight=26,VerticalContentAlignment=VerticalAlignment.Center};
        }
        static StackPanel Page(string title,string hint){
            var p=new StackPanel{Margin=new Thickness(24,19,24,14)};
            p.Children.Add(TextLine(title,18,BodyInk,true));
            var sub=TextLine(hint,13,Quiet);
            sub.Margin=new Thickness(0,4,0,17);
            p.Children.Add(sub);
            return p;
        }
        static WrapPanel Buttons(params Button[] controls){
            var row=new WrapPanel{Margin=new Thickness(0,6,0,0)};
            foreach(var b in controls){b.Margin=new Thickness(0,0,8,6);row.Children.Add(b);}
            return row;
        }
        RadioButton Tab(string title,StackPanel panel){
            var tab=new RadioButton{Style=(Style)dialog.FindResource("Nav"),Content=title,GroupName="SettingsPage",Height=54};
            tab.Checked+=delegate{
                body.Content=panel;body.ScrollToTop();Status("");
            };
            tabs.Children.Add(tab);
            return tab;
        }
        public SettingsPanel(Scheduler app,Reply data,bool proof){
            dialog=app.Dialog(app.window,"Settings",775,715,proof);
            var frame=new DockPanel{Background=Brushes.White};dialog.Content=frame;
            var top=new DockPanel();
            Docked(top,tabs,Dock.Right);
            top.Children.Add(TextLine("Settings",21,Brushes.White,true));
            Docked(frame,Pane(top,Dark,23,0),Dock.Top);
            var footer=new DockPanel();
            close.IsCancel=true;
            Docked(footer,close,Dock.Right);
            note.Margin=new Thickness(0,0,16,0);footer.Children.Add(note);
            Docked(frame,Pane(footer,Soft,23,12),Dock.Bottom);
            frame.Children.Add(body);
            first=Tab("Devices",DevicePage());
            Tab("Add device",AddPage());
            LoadDevices(data,"local");
            first.IsChecked=true;
            dialog.Closing+=(sender,e)=>{if(changing)e.Cancel=true;};
        }
        void Status(string text,bool error=false){
            note.Text=text??"";note.Foreground=error?Warning:Quiet;
        }
        async void Send(object request,string progress,Action<Reply> done,bool write=false){
            if(working)return;
            working=true;changing=write;
            tabs.IsEnabled=body.IsEnabled=false;close.IsEnabled=!write;
            Status(progress);
            try{
                var result=await Task.Run(()=>Call(request));
                if(dialog.IsVisible){Status("");done(result);}
            }catch(Exception ex){
                if(dialog.IsVisible)Status(ex.Message,true);
            }finally{
                changing=working=false;tabs.IsEnabled=body.IsEnabled=close.IsEnabled=true;
            }
        }
        DeviceInfo Selected{get{return devices.SelectedItem as DeviceInfo;}}
        void LoadDevices(Reply data,string selected){
            devices.ItemsSource=data.devices;
            devices.SelectedItem=data.devices.FirstOrDefault(d=>d.id==selected)??data.devices.First();
        }
        void ShowDevice(DeviceInfo d,bool loadOptions){
            if(d==null)return;
            if(loadOptions){
                automatic.IsChecked=d.auto;idle.IsChecked=d.idleOnly;
                minutes.Text=d.minutes.ToString();minutes.IsEnabled=d.idleOnly;
                remove.Visibility=d.custom?Visibility.Visible:Visibility.Collapsed;
            }
            address.Text=d.os+"   ·   "+(d.id=="local"?"Local computer":d.user+"@"+d.host+"   ·   SSH port "+d.port);
            string elapsed=d.idle<0?"Idle time unknown":d.idle<60?"Idle for less than a minute":
                "Idle for "+Math.Floor(d.idle/60)+" min";
            connection.Text=d.info+"    ·    "+elapsed;
            connection.Foreground=d.available?Green:Quiet;
            reservation.Text=String.IsNullOrEmpty(d.reserved)?"":d.reserved;
            reservation.Visibility=String.IsNullOrEmpty(d.reserved)?Visibility.Collapsed:Visibility.Visible;
            monitor.Text=d.idleStatus;
            monitor.Visibility=String.IsNullOrEmpty(d.idleStatus)?Visibility.Collapsed:Visibility.Visible;
        }
        StackPanel DevicePage(){
            var p=Page("Connected devices","Choose a computer to change how it accepts work. Settings apply to this device only.");
            var picker=new DockPanel();
            var probe=ActionButton("Test connection");probe.Margin=new Thickness(8,0,0,0);
            Docked(picker,probe,Dock.Right);picker.Children.Add(devices);p.Children.Add(picker);
            var facts=new StackPanel();
            facts.Children.Add(address);
            foreach(var text in new[]{connection,reservation,monitor}){
                text.Margin=new Thickness(0,4,0,0);facts.Children.Add(text);
            }
            var details=Pane(facts,Soft,14,12);details.Margin=new Thickness(0,10,0,16);p.Children.Add(details);
            p.Children.Add(automatic);
            var autoHelp=TextLine("When this is off, you can still choose this computer in Add task.",12,Quiet);
            autoHelp.Margin=new Thickness(21,0,0,11);p.Children.Add(autoHelp);
            p.Children.Add(idle);
            var idleHelp=TextLine("Keyboard or mouse activity pauses work at the next safe point. Work resumes after the idle period. If activity cannot be checked, work waits.",12,Quiet);
            idleHelp.Margin=new Thickness(21,0,0,10);p.Children.Add(idleHelp);
            var threshold=new StackPanel{Orientation=Orientation.Horizontal,Margin=new Thickness(21,0,0,13)};
            threshold.Children.Add(TextLine("Resume after",13,BodyInk));
            minutes.Width=67;minutes.Margin=new Thickness(8,0,8,0);minutes.MaxLength=3;
            threshold.Children.Add(minutes);threshold.Children.Add(TextLine("minutes of inactivity (1–240)",13,Quiet));
            p.Children.Add(threshold);
            var save=ActionButton("Save settings",true);p.Children.Add(Buttons(save,remove));
            devices.SelectionChanged+=delegate{Status("");ShowDevice(Selected,true);};
            idle.Click+=delegate{minutes.IsEnabled=idle.IsChecked==true;};
            probe.Click+=delegate{
                string id=Selected.id;
                Send(new{action="deviceProbe",id=id},"Checking connection and desktop activity…",r=>{
                    var d=r.devices.First(x=>x.id==id);ShowDevice(d,false);
                    Status(d.available?"Connection verified.":"Check the connection details above.",!d.available);
                });
            };
            save.Click+=delegate{
                int n;
                if(idle.IsChecked!=true)minutes.Text=Selected.minutes.ToString();
                if(!Int32.TryParse(minutes.Text,out n)||n<1||n>240){
                    Status("Enter an idle period from 1 to 240 minutes.",true);minutes.Focus();return;
                }
                Send(new{action="deviceSave",id=Selected.id,auto=automatic.IsChecked==true,idleOnly=idle.IsChecked==true,minutes=n},
                    "Saving settings…",r=>{LoadDevices(r,r.id);Status(r.message);},true);
            };
            remove.Click+=delegate{
                if(MessageBox.Show(dialog,"Remove "+Selected.name+" from this scheduler? Its files will stay on the computer.",
                    Product,MessageBoxButton.YesNo,MessageBoxImage.Question,MessageBoxResult.No)!=MessageBoxResult.Yes)return;
                Send(new{action="deviceRemove",id=Selected.id},"Removing device…",r=>{LoadDevices(r,"local");Status(r.message);},true);
            };
            return p;
        }
        StackPanel AddPage(){
            var p=Page("Add an SSH device","The computer needs key-based SSH and SFTP, Python 3.11–3.14 with venv and a working NVIDIA driver.");
            system.ItemsSource=new[]{"Windows","Linux"};system.SelectedIndex=0;
            label.MaxLength=60;port.MaxLength=5;
            p.Children.Add(Line("Device name (optional)",label));
            p.Children.Add(Line("Operating system",system));
            var endpoint=new DockPanel();
            port.Width=69;Docked(endpoint,port,Dock.Right);
            var title=TextLine("Port",13,BodyInk,true);title.Margin=new Thickness(13,0,9,0);
            Docked(endpoint,title,Dock.Right);endpoint.Children.Add(host);
            p.Children.Add(Line("Hostname or IP address",endpoint));
            p.Children.Add(Line("SSH username",user));
            p.Children.Add(Line("ED25519 host fingerprint",fingerprint,"Copy the SHA256 fingerprint directly from the new computer."));
            var path=new DockPanel();var browse=ActionButton("Browse…");
            browse.Margin=new Thickness(8,0,0,0);Docked(path,browse,Dock.Right);path.Children.Add(key);
            p.Children.Add(Line("Local SSH key (optional)",path,"Leave blank for ~/.ssh/id_ed25519, or choose an ED25519 private key file on this laptop."));
            browse.Click+=delegate{
                var file=new Microsoft.Win32.OpenFileDialog{Title="Select local SSH key",CheckFileExists=true,
                    InitialDirectory=System.IO.Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.UserProfile),".ssh")};
                if(file.ShowDialog(dialog)==true)key.Text=file.FileName;
            };
            p.Children.Add(TextLine("Setup verifies the host key and installs the compute environment in PeptideStudio under the remote user’s home folder. This may take several minutes.",12,Quiet));
            var add=ActionButton("Verify and add device",true);p.Children.Add(Buttons(add));
            add.Click+=delegate{
                int n;
                if(!Int32.TryParse(port.Text,out n)||n<1||n>65535){Status("Use a port from 1 to 65535.",true);return;}
                if(String.IsNullOrWhiteSpace(host.Text)||String.IsNullOrWhiteSpace(user.Text)||String.IsNullOrWhiteSpace(fingerprint.Text)){
                    Status("Enter the address, SSH username and host fingerprint.",true);return;
                }
                Send(new{action="deviceAdd",name=label.Text,os=system.SelectedItem.ToString(),host=host.Text,
                        user=user.Text,port=n,fingerprint=fingerprint.Text,key=key.Text},
                    "Verifying SSH and preparing the compute environment…",r=>{
                        label.Text=host.Text=user.Text=fingerprint.Text=key.Text="";port.Text="22";
                        LoadDevices(r,r.id);first.IsChecked=true;Status(r.message);
                    },true);
            };
            return p;
        }
    }
}
