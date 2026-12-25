/* ELF Fast Fourier Transform Version 1 */

#include "RadScope.h"
//  File Scope Graphic Control values

    int 		textStartY = 5,
            textHeight = 18,
            leftStartX = 5,
            plotWidth = 130,
            editStartX = (2*leftStartX) + (3*plotWidth), // test 11/7/6
            //325,
            editHeight = 18*textHeight,
            editStartY = textStartY + textHeight,
            buttonWidth = 35,
            buttonHeight = 30,
            button3StartX= editStartX - buttonWidth,
            button2StartX = button3StartX * 2 / 3,
            buttonStartX = button3StartX / 3,
            comboStartY = textStartY + buttonHeight + textHeight,
            labelWidth = 150,
            labelHeight = 22,
            editWidth = 310,
            labelStartX = editStartX + editWidth,
            textStartX = labelStartX + 195;

using namespace :: RADSCOPE;

// ELF_FFT class - See RadScope.h for Declaration

/************************calfft() function ********************/

struct complx*
ELF_FFT::calfft(double *head,int numsamps){

	struct complx *ahead;	 // A Pointer to the head of the A struct
   struct complx *aptr;		/* A pointer to the complex struct */
   struct complx *ptri;    /* A pointer to the ith struct */
   struct complx *ptrj;		/* A pointer to the jth struct */
   struct complx *ptru;		/* A pointer to the U struct */
   struct complx *ptrw;		/* A pointer to the W struct */
   struct complx *ptrt;		/* A pointer to the T struct */
   struct complx *ptrip;   /* A pointer to the ipth struct */
//   struct complx *holdnextptr;
//   struct complx *holdprevptr;
//   struct samps *sptr;	/* A pointer to the samples struct */
   double logn,div,max = 0,min = 0;
   int n,m,x, nv2, nm1, i, j, k, l, le, le1, ip;

   if(head == NULL) return NULL;   // No Data
   logn = log(numsamps+1)/log(2);   /* The samps + 1 fixes bug in (int) */
	m=(int)logn;
   n=(int)pow(2,m);
   nv2=n/2;
   nm1=n-1;
//	nm1 = nv2 -1; // Test for half process

   /* Get a String of Structures */
   if((ahead=compalloc(n)) == NULL) return NULL;

   // Initialize array pointer
   ptrarray[0] = NULL;

   /* Load the A Values, apply hanning & find min & max */
   aptr = ahead;
   for(x=1;x<=n;x++){
/*   	if(x > 1 && x < n) aptr->real =   // apply hanning 10/13/6
      	0.05 * head[x-2] +            // Modified Hanning to reduce slope
         0.9 * head[x-1] +
         0.05 * head[x];
   	else aptr->real = head[x-1];    */
      aptr->real = head[x-1];      // w/o hanning test
      if(aptr->real > 0 && aptr->real > max) max = aptr->real;
      if(aptr->real < 0 && aptr->real < min) min = aptr->real;
      aptr = aptr->next;
   } /* End for */
   if(max >= -min) div = max;
   else div = -min;
   // Normalize the Data
   for(aptr = ahead; aptr != NULL; aptr = aptr->next) {
   	aptr->real = aptr->real / div;
   } // end for aptr
/* Get some Structures */
	if((ptru=compalloc(1)) == NULL) return NULL;
	if((ptrw=compalloc(1)) == NULL) return NULL;
	if((ptrt=compalloc(1)) == NULL) return NULL;

/* Start of FFT Cal */

	j=1;
   for(i=1;i<=nm1;i++){			/* First for */
   	if (i<j){
      	aptr= ahead;
/*	     	for(x=1;x<=n;x++){	/* Second for replaced by getith()
         	if (x==i) ptri=aptr;
            if (x==j) ptrj=aptr;
            aptr=aptr->next;}  End second for */
         if((ptri=getith(aptr,i,n))==NULL) return NULL;
         if((ptrj=getith(aptr,j,n))==NULL) return NULL;
/*         holdnextptr = ptri->next;  // Slower than orig
         holdprevptr = ptri->prev;
         ptri->next = ptrj->next;   // swap location of nodes i & j
         ptri->prev = ptrj->prev;
         ptrj->next->prev = ptri;
         ptrj->prev->next = ptri;
         ptrj->next = holdnextptr;
         ptrj->prev = holdprevptr;   */
         ptrt->real=ptrj->real;
         ptrt->imag=ptrj->imag;
//         ptrt->mag=ptrj->mag;
//         ptrt->angle=ptrj->angle;

         ptrj->real=ptri->real;
         ptrj->imag=ptri->imag;
//         ptrj->mag=ptri->mag;
//         ptrj->angle=ptri->angle;

         ptri->real=ptrt->real;
         ptri->imag=ptrt->imag;
//         ptri->mag=ptrt->mag;
//         ptri->angle=ptrt->angle;
      } /* End if */
      k=nv2;
      for( ; k<j ; ){		/* Third For */
      j=j-k;
      k=k/2;
      }	/* End third for */
      j=j+k;
   }  /* End First for */
	for(l=1;l<=m;l++){		/* Fourth for */
   	le=(int)pow(2,l);
      le1=le/2;
      ptru->real=1;
      ptru->imag=0;
//      if(ctov(ptru)<0) return NULL;
      ptrw->real=cos(M_PI/le1);
      ptrw->imag=-sin(M_PI/le1);
//      if(ctov(ptrw)<0) return NULL;
      for(j=1;j<=le1;j++) {	/* Fifth for */
      	for(i=j;i<=n;i=i+le){  /* Sixth for */
         ip=i+le1;
         aptr=ahead;
         if((ptrip=getith(aptr,ip,n))==NULL) return NULL;
            											/* Complex multiply */
         ptrt->real=(ptrip->real * ptru->real)-(ptrip->imag * ptru->imag);
         ptrt->imag=(ptrip->real * ptru->imag)+(ptrip->imag * ptru->real);
//         ptrt->real=real;    // posible direct load
//         ptrt->imag=imag;
//         if(ctov(ptrt)<0) return NULL;
         aptr=ahead;
         if((ptri=getith(aptr,i,n))==NULL) return NULL;
         ptrip->real=ptri->real-ptrt->real;    /* Complex Subtract*/
         ptrip->imag=ptri->imag-ptrt->imag;
//         if(ctov(ptrip)<0)	return NULL;
         ptri->real=ptri->real+ptrt->real;   /* Complex add */
         ptri->imag=ptri->imag+ptrt->imag;
//         if(ctov(ptri)<0) return NULL;
         } /* End Sixth for */
                                              /* Complex multiply */
   	ptru->real=(ptru->real * ptrw->real)-(ptru->imag * ptrw->imag);
      ptru->imag=(ptru->real * ptrw->imag)+(ptru->imag * ptrw->real);
//      ptru->real=real;       // possible direct to ptru
//      ptru->imag=imag;
//      if(ctov(ptru)<0) return NULL;
      } /* End Fifth for */
   }      /* End Fourth for */
   return ahead;
   } /* End calfft() */
/************************getith() function *********************/

struct complx*
ELF_FFT::getith(struct complx *ptr,int i,int m){

	int n;
   struct complx *ptri;
/*
// New 9/14/6     Did Not Work

if(ptrarray[0] == NULL) { // Initialize array
   ptri = ptr;
   for(n = 0; n < m; n++) {
      if(ptri == NULL) break; // ran out of data
   	ptrarray[n] = ptri;
      ptri = ptri->next; }
   maxn = n;
   } // end if(ptrarray

if(m > maxn) return NULL;     // Not indexed that high

return ptrarray[i];     */
   // Old Code prior to 9/14/6
   ptri=ptr;
   for(n=1;n<=m;n++) {
   	if(ptri==NULL) break;
      if(n==i) return(ptri);
      ptri=ptri->next; }
//   printf("Node Not found in getith()\n");
   return(NULL);    
} /* End getith() */

/*********************** ctov()function ************************/

int
ELF_FFT::ctov(struct complx *ptr){
   double phi;

   if(fabs(ptr->real)<1E-10) ptr->real=0.0;
   if(fabs(ptr->imag)<1E-10) ptr->imag=0.0;  /* Eliminate small vals */
   if(ptr->real==0.0){
      if(ptr->imag>0.0){
   		ptr->mag=ptr->imag;
      	ptr->angle= M_PI / 2.0;}
      else {
      	ptr->mag=-ptr->imag;
      	ptr->angle= -M_PI/2; }
      if(ptr->imag == 0.0){
       	ptr->angle= 0.0;
         ptr->mag = 0.0; }
      return(0);}
   if(ptr->imag==0.0){
   	if(ptr->real > 0) {
   		ptr->mag=ptr->real;
      	ptr->angle=0.0; }
      else {
      	ptr->mag = -ptr->real;
         ptr->angle = M_PI; }
      return(0);}
   phi = atan2(ptr->imag,ptr->real);
   ptr->mag=ptr->real/cos(phi);
   ptr->angle = phi;
   return(0);
   }  /* End ctov() */
/************************ vtoc() function **********************/
/*    Disabled 9/14/6 Not needed
int
ELF_FFT::vtoc(struct complx *ptr){

if(fabs(ptr->mag)<1E-10) ptr->mag = 0.0; // Eliminate small vals
	ptr->real = ptr->mag * cos(ptr->angle);
   ptr->imag = ptr->mag * sin(ptr->angle);
   return (0);
   } // End vtoc()  */
/************************ compalloc() function *****************/

struct complx*
ELF_FFT::compalloc(int x){
   struct complx *ptr; /* A pointer to the complex struct */
   struct complx *firstptr; /* The pointer to the first node */
   struct complx *prevptr; /* A pointer to the complex struct */
   int n;

   prevptr = NULL;
   for (n=1;n<=x;n++){
   	if((ptr=(struct complx*)malloc(sizeof(struct complx)))==NULL){
      	return (NULL);}
   	if(n==1) firstptr=ptr;
      ptr->next = NULL;
      ptr->real = 0.0;
      ptr->imag = 0.0;
      ptr->mag = 0.0;
      ptr->angle = 0.0;
      if(prevptr != NULL) {
      	prevptr->next = ptr;
         ptr->prev = prevptr;}
      else ptr->prev = NULL;
      prevptr = ptr;
      } /* End for */
   return(firstptr);
   }  /* End compalloc() function */

// TELF_FFTEdit class - See RadScope.h for Declaration

DEFINE_RESPONSE_TABLE1(TELF_FFTEdit, TRichEdit)
  EV_COMMAND(CM_EDITCUT,     CmEditCut),
  EV_COMMAND(CM_EDITCOPY,    CmEditCopy),
  EV_COMMAND(CM_EDITPASTE,   CmEditPaste),
  EV_COMMAND(CM_EDITDELETE,  CmEditDelete),
//  EV_COMMAND(CM_FFT_1CLEAR,   CmELF_FFTClear),
  EV_COMMAND(CM_EDITUNDO,    CmEditUndo),
//  EV_COMMAND_ENABLE(CM_FFT_1CLEAR,   CeELF_FFTClear),
  EV_COMMAND_ENABLE(CM_EDITUNDO,   CeEditUndo),
  EV_WM_KEYDOWN,
  EV_WM_LBUTTONDOWN,
  EV_WM_VSCROLL,
  EV_WM_SETFOCUS,
  EV_WM_CLOSE,
END_RESPONSE_TABLE;

const unsigned TELF_FFTEdit::EditTextLen   = 2000;

void
TELF_FFTEdit::EvClose()
{
TELF_FFTMDIChild* Myparent = TYPESAFE_DOWNCAST(Parent, TELF_FFTMDIChild);
   CHECK(Myparent);
   Myparent->CloseThis();
}

void
TELF_FFTEdit::SetupWindow()
{
  TRichEdit::SetupWindow();
  undoenable = false;        // Initial Value
  fft_1clearenable                   = false;
  keydisable = false;
  TRichEdit::FileData.SetFilter(
      "ELF_FFT Data files (*ELF_FFT.CSV)\0*ELF_FFT.CSV;\0AllFiles (*.*)\0*.*\0") ;
}
void
TELF_FFTEdit::EvSetFocus(THandle hWndLostFocus)
{
   TMDIClient* client = TYPESAFE_DOWNCAST(Parent->Parent,TMDIClient);
   CHECK(client);
   TMDIChild* Myparent = TYPESAFE_DOWNCAST(Parent, TMDIChild);
   CHECK(Myparent);
   TMDIChild* Activeparent =  client->GetActiveMDIChild();
   if(Myparent == Activeparent)
   	TRichEdit::EvSetFocus(hWndLostFocus);
   else Activeparent -> SetFocus();
}
void
TELF_FFTEdit::EvVScroll(uint scrollcode,uint thumbpos, HWND hwndctl)
{
TRichEdit::EvVScroll(scrollcode,thumbpos,hwndctl);
//NotifyParent(CN_UPDATE5);
}

// The next function group simply notifies the app to update the text fields
// then calls the base class version to do the actual processing.
//

void
TELF_FFTEdit::CmEditCut()
{
  LastKBOpStr = "Cut";
  undoenable = true;
  NotifyParent(CN_UPDATE5);
  TRichEdit::CmEditCut();
}

void
TELF_FFTEdit::CmEditCopy()
{
  LastKBOpStr = "Copy";
  NotifyParent(CN_UPDATE5);
  TRichEdit::CmEditCopy();
}

void
TELF_FFTEdit::CmEditPaste()
{
  LastKBOpStr = "Paste";
  undoenable = true;
  NotifyParent(CN_UPDATE5);
  TRichEdit::CmEditPaste();
  NotifyParent(CN_UPDATE5);
}

void
TELF_FFTEdit::CmEditDelete()
{
  LastKBOpStr = "Delete";
  TRichEdit::CmEditDelete();
  NotifyParent(CN_UPDATE5);
}

void
TELF_FFTEdit::CmELF_FFTClear()
{
//if(CanClear()) {           // NewFile Calls CanClear()
  TRichEdit::NewFile();
  if(GetLineIndex(-1) == 0 &&
  		GetNumLines() == 1
      && GetLineLength(0) == 0) {   // File Cleared
  TELF_FFTEdit::EmptyUndoBuffer();
  ValidDataStr = "  < None > ";
//  ELF_FFTFileStr = "<None>" ;
  LastKBOpStr = "New";
  undoenable = false;
  fft_1clearenable = false;
  NotifyParent(CN_UPDATE5);
  }
}
void
TELF_FFTEdit::CeELF_FFTClear(TCommandEnabler& ce)
{
	ce.Enable(fft_1clearenable);
}

void
TELF_FFTEdit::CmEditUndo()
{
  TRichEdit::CmEditUndo();
  TELF_FFTEdit::EmptyUndoBuffer();
  LastKBOpStr = "Undo";
  undoenable = false;
  NotifyParent(CN_UPDATE5);
}
void
TELF_FFTEdit::CeEditUndo(TCommandEnabler& ce)
{
	ce.Enable(undoenable);
}
void
TELF_FFTEdit::EmptyUndoBuffer()
{
	TRichEdit::EmptyUndoBuffer();
}
void
TELF_FFTEdit::EvKeyDown(uint key, uint repeatCount, uint flags)
{
static uint prevkey;
static uint i;
	if(keydisable) return;
  TRichEdit::EvKeyDown(key, repeatCount, flags);  // Pass event on
  LastKBOpStr = "Key";
  if(key==67 && prevkey==17) LastKBOpStr = "Ctrl+C";
  if(key==86 && prevkey==17) LastKBOpStr = "Ctrl+V";
  if(key==88 && prevkey==17) LastKBOpStr = "Ctrl+X";
  if(key==90 && prevkey==17) LastKBOpStr = "Ctrl+Z";
  if(repeatCount>0 && key==17) {
   i++;
  	if(i>=2) prevkey=key; }
  else {
  	prevkey=0;
   i=0;
   if(key==46)  // Delete
      LastKBOpStr = "Del";
   undoenable = true;
   }
  NotifyParent(CN_UPDATE5);    // update KBOpStr
}

void
TELF_FFTEdit::EvLButtonDown(uint modKeys, TPoint& point)
{
  TRichEdit::EvLButtonDown(modKeys, point);
  NotifyParent(CN_UPDATE5);
}

//
// NotifyParent(). 'easy' method of notifing the parent of an event.
// Notifies immediately
void
TELF_FFTEdit::NotifyParent(int notification)
{
  Parent->SendNotification(Attr.Id, notification, HWindow);
}

//
// SaveELF_FFT().  Save text portion of edit control to a file.
//
void
TELF_FFTEdit::SaveELF_FFT()
{

  SaveAs();
    unsigned j;
 if(FileName != NULL) {
    for(ELF_FFTFileStr = FileData.FileName ;
    	(j = ELF_FFTFileStr.find("\\"))!= NPOS ;
      ELF_FFTFileStr=ELF_FFTFileStr.substr(j+1,
      ELF_FFTFileStr.length()-j));
  	LastKBOpStr = "Save";
  	NotifyParent(CN_UPDATE5);}
}

//
// Open().  Restore or read in text from a file.  Uses the first
// 'EditTextLen' characters from file.
//
 void
TELF_FFTEdit::Open()
{
/*  int lineindex, maxlines, linelength;
  
  TRichEdit::Open();
  if(FileName !=NULL) {
  ValidDataStr = "    <None>";
  LastKBOpStr = "Open";
  undoenable = false;
  unsigned j;
    for(ELF_FFTFileStr = TEditFile::FileName ;
    	(j = ELF_FFTFileStr.find("\\")) != NPOS ;
      ELF_FFTFileStr=ELF_FFTFileStr.substr(j+1,
      ELF_FFTFileStr.length()-j));
  NotifyParent(CN_UPDATE5);
  maxlines = GetNumLines()-1;
  linelength=GetLineLength(maxlines);
  SetCaretPos(0,(lineindex=GetLineIndex(maxlines)));
  SetSelection(lineindex+linelength,lineindex+linelength);
  if(maxlines>18) TRichEdit::Scroll(0,maxlines-18);
  }
  else 
  LastKBOpStr = "Cancel";
  NotifyParent(CN_UPDATE5);  */
}

//
// class TELF_FFTMDIChild  See RadScope.h for declaration

DEFINE_RESPONSE_TABLE1(TELF_FFTMDIChild, TMDIChild)
  EV_CHILD_NOTIFY(ID_FFT_1_EDIT, CN_UPDATE5, CmUpdate),
  EV_COMMAND(CM_SAVE_TEXT,           CmSaveText),
//  EV_COMMAND(CM_FFT_1OPEN,			 CmELF_FFTOpen),
//  EV_COMMAND_ENABLE(CM_FFT_1OPEN,   CeELF_FFTOpen),
  EV_COMMAND(CM_FILENEW,				 CmFileNew),
//  EV_COMMAND(ID_ENTERDATA,           CmEnterData),
//  EV_COMMAND(ID_OPENDATA,           CmOpenData),
//  EV_COMMAND(ID_NEWDATA,           CmNewData),
//  EV_COMMAND(ID_SIMULATION,           CmSimulation),
//  EV_COMMAND_ENABLE(CM_FFT_1,	  CeELF_FFT),
  EV_WM_GETMINMAXINFO,
  EV_WM_SIZE,
  EV_WM_SETFONT,
  EV_WM_EXITSIZEMOVE,
  EV_WM_CLOSE,
END_RESPONSE_TABLE;


const unsigned TELF_FFTMDIChild::InputTextLen  = 40;
const unsigned TELF_FFTMDIChild::FirstNChars   = 5;

// Button Control functions.
/* void
TELF_FFTMDIChild::CmOpenData()
{
// ELF_FFTEditCntl-> Open();
// ELF_FFTEditCntl->keydisable = false;
// UpdateTextFields();
}        */
void
TELF_FFTMDIChild::CmNewData()
{
ELF_FFTEditCntl->CmELF_FFTClear();
if(ELF_FFTEditCntl->GetLineIndex(-1) == 0 &&
	ELF_FFTEditCntl->GetNumLines() == 1  &&
   ELF_FFTEditCntl->GetLineLength(0) == 0) {   // File Cleared
}
}
//  Override of SetFocus to fix focus bug
void
TELF_FFTMDIChild::SetFocus()
{
	if(ELF_FFTEditCntl != NULL) ELF_FFTEditCntl->SetFocus();
}


void
TELF_FFTMDIChild::CeELF_FFT(TCommandEnabler& ce)
{
	ce.Enable(fft_1enable);
}

TELF_FFTMDIChild::TELF_FFTMDIChild(TEditMDIClient& parent,
	const char* title, TWindow* clientwindow)
	: TMDIChild(parent,title,clientwindow)
{
	GetDataEditCntl = NULL;
// Load the application pointer
  application = TYPESAFE_DOWNCAST(GetApplication(),
  		TMasterEditApp);
  CHECK(application);
// Initialize Pointer
  fftcode = NULL;
  // Setup EDit Control
  ELF_FFTEditCntl = new TELF_FFTEdit(this, ID_FFT_1_EDIT, "", editStartX,
  		editStartY, editWidth, editHeight);

  // setup debug text areas.
if(debug) {
  new TStatic(this, -1, "Number of lines:",  labelStartX, textStartY,
              200, textHeight, 16);
  NbrLinesText = new TStatic(this, -1, "0",  textStartX, textStartY,
              50, textHeight, 5);
  new TStatic(this, -1, "current line number:",  labelStartX,
              textStartY + textHeight, 200, textHeight, 20);
  CurLineNbrText = new TStatic(this, -1, "0",  textStartX,
              textStartY + textHeight, 50, textHeight, 5);
  new TStatic(this, -1, "5 chars of current line:",  labelStartX,
              textStartY + textHeight * 2, 220, textHeight, 24);
  CurLineText = new TStatic(this, -1, "",  textStartX,
              textStartY + textHeight * 2, FirstNChars * 10, textHeight,
              FirstNChars);
  new TStatic(this, -1, "length of current line:",  labelStartX,
              textStartY + textHeight * 3, 230, textHeight, 23);
  CurLineLenText = new TStatic(this, -1, "0",  textStartX,
              textStartY + textHeight * 3, 50, textHeight, 5);
  new TStatic(this, -1, "1st visible line number:",  labelStartX,
              textStartY + textHeight * 4, 220, textHeight, 24);
  FirstVisibleLineText = new TStatic(this, -1, "0",  textStartX,
              textStartY + textHeight * 4, 50, textHeight, 5);
  new TStatic(this, -1, "edit control modified:",  labelStartX,
              textStartY + textHeight * 5, 220, textHeight, 22);
  IsModifiedText = new TStatic(this, -1, "No",  textStartX,
              textStartY + textHeight * 5, 50, textHeight, 5);
  new TStatic(this, -1, "last keyboard operation:",  labelStartX,
              textStartY + textHeight * 6, 220, textHeight, 25);
  LastKBOpText = new TStatic(this, -1, "",  textStartX,
              textStartY + textHeight * 6, 50, textHeight, 5);
  new TStatic(this, -1, "5 chars selected text:",  labelStartX,
              textStartY + textHeight * 7, 220, textHeight, 22);
  CurSelText= new TStatic(this, -1, "",  textStartX,
              textStartY + textHeight * 7, FirstNChars * 10, textHeight,
              FirstNChars);
  new TStatic(this, -1, "Font Height",  labelStartX,
              textStartY + textHeight * 8, 220, textHeight, 22);
  FontHeightText= new TStatic(this, -1, "",  textStartX,
              textStartY + textHeight * 8, 50, textHeight,5);
  new TStatic(this, -1, "Valid Data",  labelStartX,
              textStartY + textHeight * 9, 245, textHeight, 22);
  ValidDataText= new TStatic(this, -1, "",  labelStartX,
              textStartY + textHeight * 10, 245, 6*textHeight,
              100);
  }   // end if debug
  fft_1enable = true;   //ReInitialize value for new instance
  fft_1enable = false;
  fft_1complete = false;
  ch0fftptr = NULL;
  ch1fftptr = NULL;
  ch2fftptr = NULL;
  ch3fftptr = NULL;
  crossptr = NULL;
  sumptr = NULL;
  chan0 = false;
  chan1 = false; 
  chan2 = false;
  chan3 = false;
}

// Set minimum size child window
void
TELF_FFTMDIChild::EvGetMinMaxInfo(MINMAXINFO far& mminfo)
{
	if(debug) mminfo.ptMinTrackSize.x = textStartX +60;
   else mminfo.ptMinTrackSize.x = labelStartX + 10;
   mminfo.ptMinTrackSize.y = editStartY + editHeight + 3 * textHeight + 20;
//   mminfo.ptMaxTrackSize.x = mminfo.ptMinTrackSize.x + 10;
//   mminfo.ptMaxTrackSize.y = mminfo.ptMinTrackSize.y + 10;
}

void
TELF_FFTMDIChild::SetupWindow()
{
TFont& GetFont();
void SetFontInfo(LOGFONT& lf);
string filename;  
size_t pos;
closepending = false;
char buf[10];

  TMDIChild::SetupWindow();  
   filename = application->mptr->efile;
   sprintf(buf,"ELF_FFT%i.csv",atoi(Title));
   if((pos = filename.find(".")) != NPOS)
   	filename.replace(pos,4,buf);
   ELF_FFTEditCntl->SetFileName(filename.c_str());
   ELF_FFTEditCntl->ELF_FFTFileStr = filename;
  editcomplete = false;   // Initialize bools
  recheckline = false;
  recheckall = false;
  fft_1open = true;
  ELF_FFTEditCntl -> EnableWindow(false);  //Disable Key input
//  ELF_FFTEditCntl-> SetFocus();
  // Setup the Edit Control
  TRichEdit* editptr =TYPESAFE_DOWNCAST(ELF_FFTEditCntl, TRichEdit);
  CHECK(editptr);
  editptr->GetCharFormat(tformat,true);
  tformat.SetFontInfo( LabelFontRec);  // Gets Font -- not set
  editptr->SetFormat(SF_TEXT);    // Set Format to Text rather than RTF
  LabelFontRec.lfHeight = 9; //textHeight;   // Set Font to Fixed height
  tformat.GetFontInfo(LabelFontRec);    // Sets Font -- not get
  editptr->SetCharFormat(tformat,SCF_SELECTION); // Set TRichEdit
  UpdateTextFields();
}
void
TELF_FFTMDIChild::WriteLine0()
{
char buf[200];
int line,i;
string linetext;
struct complx *ptr,*ptr0, *ptr1,*ptr2,*ptr3;
double cum, mean, meanJy, bw;

if(inputptr == NULL) return; // Fail

ELF_FFTEditCntl-> MessageStr = "";

if(GetDataEditCntl!= NULL) {
   SourceFileStr = GetDataEditCntl->GetDataFileStr;
   GetDataEditCntl->GetLine(buf,44,0);
   ELF_FFTEditCntl->Insert("ELF FFT Results\n");
   ELF_FFTEditCntl->Insert("Source File : ,");
   ELF_FFTEditCntl->Insert(SourceFileStr.c_str());
   ELF_FFTEditCntl->Insert("\n");
   for(line = 1; /* Infinite Loop */ ; line++) {
      if(line>GetDataEditCntl->GetNumLines())return; // No Start
   	GetDataEditCntl->GetLine(buf,199,line);
      ELF_FFTEditCntl->Insert(buf);
      linetext = buf;
      linetext.set_case_sensitive(0);   // Not Case Sensitive
      if(linetext.find("LMST") != NPOS) break;  // Exit Loop
      }
   ELF_FFTEditCntl->Insert(
   	"RefMin,Int Jy(0),Int Jy(1),Int Jy(2),Int Jy(3)\n");
   if(inputptr->div0 != 0 && inputptr->div1 != 0)
   	sprintf(buf,"%.3f,%.0f,%.0f,%.0f,%.0f\n",inputptr->min,
   	inputptr->cum0/inputptr->div0,
      inputptr->cum1/inputptr->div0,
      inputptr->cum2/inputptr->div1,
      inputptr->cum3/inputptr->div1);
   else {
   	if(inputptr->div0 != 0)
   	sprintf(buf,"%.3f,%.0f,%.0f\n",inputptr->min,
   	inputptr->cum0/inputptr->div0,
      inputptr->cum1/inputptr->div0);
      if(inputptr->div1 != 0) 
   	sprintf(buf,"%.3f,,,%.0f,%.0f\n",inputptr->min, 
      inputptr->cum2/inputptr->div1,
      inputptr->cum3/inputptr->div1); }
   ELF_FFTEditCntl->Insert(buf);
   }
samprate = inputptr->fftsamprate;
ELF_FFTEditCntl->MessageStr = "Processing";
UpdateTextFields();
ELF_FFTEditCntl->MessageStr = "";

// note inputptr was loaded by the calling function as a class variable
if(inputptr->fftin0ptr != NULL) chan0 = true;
else chan0 = false;
if(inputptr->fftin1ptr != NULL) chan1 = true;
else chan1 = false; 
if(inputptr->fftin2ptr != NULL) chan2 = true;
else chan2 = false;
if(inputptr->fftin3ptr != NULL) chan3 = true;
else chan3 = false;

if(chan0) {
	if((ch0sampsptr = LoadSamps(0)) == NULL){
	 sprintf(buf," LoadSamps Failed");
    ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr + buf;
    return;}
	else {
    sprintf(buf,"Ch0 %i FFTSamps",ch0FFTsamps);
    ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr + buf; }
   if(fftcode == NULL)	fftcode = new ELF_FFT;
   UpdateTextFields();
   if((ch0fftptr=fftcode->calfft(ch0sampsptr,ch0samps))== NULL){
    	ELF_FFTEditCntl->MessageStr =  ELF_FFTEditCntl->MessageStr +
          	" Cal FFt Fail" ;
      return; }
   else {
   	// Find the mean
    	i = 0;
      cum = 0;
    	for(ptr=ch0fftptr; ptr!=NULL; ptr = ptr->next) {  
    		if(i > ch0FFTsamps/2) break; // lower half +1
         fftcode->ctov(ptr);
         ptr->mag = ptr->mag * ptr->mag; // square
         ptr->angle = ptr->angle * 2;
         ptr->real = ptr->mag * cos(ptr->angle);
         ptr->imag = ptr->mag * sin(ptr->angle);
         cum = cum + ptr->mag;
         i++;
         } // End for ptr=
      mean = cum / i;
      bw  = GetFreq(2,ch0FFTsamps,0);
   	ELF_FFTEditCntl->Insert("CH0 FREQ,REAL,IMAG,MAG,ANGLE\n");
    	i = 0;
    	for(ptr=ch0fftptr; ptr!=NULL; ptr = ptr->next) {  
    		if(i > ch0FFTsamps/2) break; // Printout lower half +1
         // Normalize
         ptr->real = ptr->real / mean;
         ptr->imag = ptr->imag / mean;
         ptr->mag = ptr->mag / mean;
    		sprintf(buf,"%.1f,%g,%g,%g,%g\n",
      	(ptr->freq = GetFreq(i+1,ch0FFTsamps,0)),
      	ptr->real * inputptr->cum0 / (inputptr->div0 * bw) // Restore Jy
         ,ptr->imag * inputptr->cum0 /(inputptr->div0 * bw)
   		,ptr->mag * inputptr->cum0 / (inputptr->div0 * bw)
         ,ptr->angle );
      ELF_FFTEditCntl->Insert(buf);
      i++; }
    ELF_FFTEditCntl->Insert("END CH0 DATA\n");
    UpdateTextFields();
    } // End else
   }    // End if chan0
if(chan1) {
	if((ch1sampsptr = LoadSamps(1)) == NULL){
	 sprintf(buf," LoadSamps Failed");
    ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr + buf; }
	else {
    sprintf(buf," Ch1 %i FFTSamps",ch1FFTsamps);
    ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr + buf;
    if(fftcode == NULL)	fftcode = new ELF_FFT;
    UpdateTextFields();
    if((ch1fftptr=fftcode->calfft(ch1sampsptr,ch1samps)) != NULL)
    ELF_FFTEditCntl->Insert("CH1 FREQ,REAL,IMAG,MAG,ANGLE\n");
    else { 
    	ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr +
      "Cal FFT Failed";
      return; }
   	// Find the mean
    	i = 0;
      cum = 0;
    	for(ptr=ch1fftptr; ptr!=NULL; ptr = ptr->next) {
    		if(i > ch1FFTsamps/2) break; // lower half +1
         fftcode->ctov(ptr);
         ptr->mag = ptr->mag * ptr->mag; // square
         ptr->angle = ptr->angle * 2;
         ptr->real = ptr->mag * cos(ptr->angle);
         ptr->imag = ptr->mag * sin(ptr->angle);
         cum = cum + ptr->mag;
         i++;
         } // End for ptr=
      mean = cum / i;   
      bw  = GetFreq(2,ch1FFTsamps,1);

    i = 0;
    for(ptr=ch1fftptr; ptr!=NULL; ptr = ptr->next) { 
    		if(i > ch1FFTsamps/2) break; // Printout lower half +1  
         // Normalize
         ptr->real = ptr->real / mean;
         ptr->imag = ptr->imag / mean;
         ptr->mag = ptr->mag / mean;
    		sprintf(buf,"%.1f,%g,%g,%g,%g\n",
      	(ptr->freq = GetFreq(i+1,ch1FFTsamps,1))
      	,ptr->real * inputptr->cum1 / (inputptr->div0 * bw)  // Restore Jy
         ,ptr->imag * inputptr->cum1 / (inputptr->div0 * bw)
         ,ptr->mag  * inputptr->cum1 / (inputptr->div0 * bw)
         ,ptr->angle );
      ELF_FFTEditCntl->Insert(buf);
      i++; }
    ELF_FFTEditCntl->Insert("END CH1 DATA\n");
    UpdateTextFields();
    }  // End else
   }    // End if chan1  
if(chan2) {
	if((ch2sampsptr = LoadSamps(2)) == NULL){
	 sprintf(buf," LoadSamps Failed");
    ELF_FFTEditCntl-> MessageStr = buf; }
	else {
    sprintf(buf," Ch2 %i FFTSamps",ch0FFTsamps);
    ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr + buf;
    if(fftcode == NULL)	fftcode = new ELF_FFT;
    UpdateTextFields();
    if((ch2fftptr=fftcode->calfft(ch2sampsptr,ch2samps))== NULL) {
    	ELF_FFTEditCntl->MessageStr = "FFT Failed";
      UpdateTextFields();
      return; }
    else {  
   	// Find the mean
    	i = 0;
      cum = 0;
    	for(ptr=ch2fftptr; ptr!=NULL; ptr = ptr->next) {
    		if(i > ch2FFTsamps/2) break; // lower half +1
         fftcode->ctov(ptr);
         ptr->mag = ptr->mag * ptr->mag; // square
         ptr->angle = ptr->angle * 2;
         ptr->real = ptr->mag * cos(ptr->angle);
         ptr->imag = ptr->mag * sin(ptr->angle);
         cum = cum + ptr->mag;
         i++;
         } // End for ptr=
      mean = cum / i; 
      bw  = GetFreq(2,ch2FFTsamps,2);
    	ELF_FFTEditCntl->Insert("CH2 FREQ,REAL,IMAG,MAG,ANGLE\n");
    	i = 0;
    	for(ptr=ch2fftptr; ptr!=NULL; ptr = ptr->next) {  
    		if(i > ch2FFTsamps/2) break; // Printout lower half +1  
         // Scale For the FFT
         ptr->real = ptr->real / mean;
         ptr->imag = ptr->imag / mean;
         ptr->mag = ptr->mag / mean;
    		sprintf(buf,"%.1f,%g,%g,%g,%g\n",
      	(ptr->freq = GetFreq(i+1,ch2FFTsamps,2)),
      	ptr->real  * inputptr->cum2 / (inputptr->div1 * bw)
         ,ptr->imag * inputptr->cum2 / (inputptr->div1 * bw)
         ,ptr->mag * inputptr->cum2 / (inputptr->div1 * bw)
         ,ptr->angle );
      ELF_FFTEditCntl->Insert(buf);
      i++; }
    ELF_FFTEditCntl->Insert("END CH2 DATA\n");
    UpdateTextFields();
    } // End else
   }    // End if chan2
if(chan3) {
	if((ch3sampsptr = LoadSamps(3)) == NULL){
	 sprintf(buf," LoadSamps Failed");
    ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr + buf; }
	else {
   	sprintf(buf," Ch3 %i FFTSamps",ch3FFTsamps);
    	ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr + buf;}
    if(fftcode == NULL)	fftcode = new ELF_FFT;
    UpdateTextFields();
    if((ch3fftptr=fftcode->calfft(ch3sampsptr,ch3samps)) != NULL)
    ELF_FFTEditCntl->Insert("CH3 FREQ,REAL,IMAG,MAG,ANGLE\n");
    else {
   	ELF_FFTEditCntl-> MessageStr = ELF_FFTEditCntl-> MessageStr +
      	" Cal FFT Failed";
      return; }  
   	// Find the mean
    	i = 0;
      cum = 0;
    	for(ptr=ch3fftptr; ptr!=NULL; ptr = ptr->next) {
    		if(i > ch3FFTsamps/2) break; // lower half +1
         fftcode->ctov(ptr);
         ptr->mag = ptr->mag * ptr->mag; // square
         ptr->angle = ptr->angle * 2;
         ptr->real = ptr->mag * cos(ptr->angle);
         ptr->imag = ptr->mag * sin(ptr->angle);
         cum = cum + ptr->mag;
         i++;
         } // End for ptr=
      mean = cum / i;  
      bw  = GetFreq(2,ch3FFTsamps,3);

    i = 0;
    for(ptr=ch3fftptr; ptr!=NULL; ptr = ptr->next) {
    		if(i > ch3FFTsamps/2) break; // Printout lower half +1
         // Normalize
         ptr->real = ptr->real / mean;
         ptr->imag = ptr->imag / mean;
         ptr->mag = ptr->mag / mean;
    		sprintf(buf,"%.1f,%g,%g,%g,%g\n",
      	(ptr->freq = GetFreq(i+1,ch3FFTsamps,3))
      	,ptr->real * inputptr->cum3 / (inputptr->div1 * bw) // Restore Jy
         ,ptr->imag * inputptr->cum3 / (inputptr->div1 * bw)
         ,ptr->mag  * inputptr->cum3 / (inputptr->div1 * bw)
         ,ptr->angle );
      ELF_FFTEditCntl->Insert(buf);
      i++; }
    ELF_FFTEditCntl->Insert("END CH3 DATA\n");
    UpdateTextFields();
    }  // End else
   }    // End if chan3
if(chan0 && chan1 && chan2 && chan3) {  // Calculate the Quad Cross & Sum
		meanJy = (inputptr->cum0 + inputptr->cum1
      			+ inputptr->cum2 + inputptr->cum3) /
               (4 * inputptr->div0);
      ptr0 = ch0fftptr;
      ptr1 = ch1fftptr;
      ptr2 = ch2fftptr;
      ptr3 = ch3fftptr;
      crossptr = fftcode->compalloc(ch0FFTsamps);
   	ELF_FFTEditCntl->Insert("QUAD CROSS DATA\nFREQ,REAL,IMAG,MAG,ANGLE\n");
    	i = 0;
    	for(ptr=crossptr; ptr!=NULL; ptr = ptr->next) {
    		if(i > ch0FFTsamps/2) break; // Printout lower half +1
         if(ptr0 == NULL || ptr1 == NULL || ptr2 == NULL || ptr3 == NULL) break;
         // Create Products
         ptr->freq = ptr0->freq;
         ptr->mag = sqrt(sqrt(ptr0->mag) * sqrt(ptr1->mag) *
         sqrt(ptr2->mag) * sqrt(ptr3->mag));
         ptr->angle = (ptr0->angle + ptr1->angle + ptr2->angle +
         	ptr3->angle) / 4;
         ptr->real = ptr->mag * cos(ptr->angle);
         ptr->imag = ptr->mag * sin(ptr->angle);

    		sprintf(buf,"%.1f,%g,%g,%g,%g\n",
      	ptr->freq ,
      	ptr->real * meanJy / bw // Restore Jy Val
         ,ptr->imag * meanJy / bw
         , ptr->mag * meanJy / bw
         ,ptr->angle );
      ELF_FFTEditCntl->Insert(buf);
      i++;
      ptr0 = ptr0->next;
      ptr1 = ptr1->next;
      ptr2 = ptr2->next;
      ptr3 = ptr3->next;}
    ELF_FFTEditCntl->Insert("END QUAD CROSS DATA\n");
    	ptr0 = ch0fftptr;
      ptr1 = ch1fftptr;
      ptr2 = ch2fftptr;
      ptr3 = ch3fftptr;
      sumptr = fftcode->compalloc(ch0FFTsamps);
   	ELF_FFTEditCntl->Insert("QUAD SUM DATA\nFREQ,REAL,IMAG,MAG,ANGLE\n");
    	i = 0;
    	for(ptr=sumptr; ptr!=NULL; ptr = ptr->next) {
    		if(i > ch0FFTsamps/2) break; // Printout lower half +1
         if(ptr0 == NULL || ptr1 == NULL || ptr2 == NULL || ptr3 == NULL) break;
         // Create Sum
         ptr->freq = ptr0->freq;
         ptr->real = (ptr0->real + ptr1->real + ptr2->real + ptr3->real)/4;
         ptr->imag = (ptr0->imag + ptr1->imag + ptr2->imag + ptr3->imag)/4;
         fftcode->ctov(ptr);
    		sprintf(buf,"%.1f,%g,%g,%g,%g\n",
      	ptr->freq ,
      	ptr->real * meanJy / bw // Restore Jy Val
         ,ptr->imag * meanJy / bw
         , ptr->mag * meanJy / bw
         ,ptr->angle );
      ELF_FFTEditCntl->Insert(buf);
      i++;
      ptr0 = ptr0->next;
      ptr1 = ptr1->next;
      ptr2 = ptr2->next;
      ptr3 = ptr3->next;}
    ELF_FFTEditCntl->Insert("END QUAD SUM DATA\n");
	} // End if all chans
 ELF_FFTEditCntl->keydisable = true;
 ELF_FFTEditCntl->EnableWindow(true);
 ELF_FFTEditCntl->SetFocus();
 fft_1complete = true;
 GetDataEditCntl->FFTComplete();
 UpdateTextFields();
}    // End WriteLine0
// PlotGraph()
void
TELF_FFTMDIChild::PlotGraph(TDC& dc,struct complx* data,char* title,
	int x,int y,int w, int h)
{
// double min;
double max;
int samps;
struct complx* ptr;
double Xscale,Yscale;
int i,j;
TPen greenpen(TColor::LtGreen,2);
TPen heavyblack(TColor::Black,2);
TSize size;
char buf[45];

   dc.TextOut(x,y,title,-1);
   dc.GetTextExtent(title,strlen(title),size);
   samps = 1;
   max = 0;
   for(ptr = data;ptr != NULL; ptr = ptr->next) { // Count samps, find max
   	samps++;
      if(fabs(ptr->mag) > max) max = fabs(ptr->mag); }
   if(max == 0 ) return;
   h = h - textHeight;
   y = y + textHeight;
   Yscale =(double) (h -textHeight)/max;
   Xscale = (double)w/(samps/2);
   j = x + 2;
   ptr=data;
   dc.SelectObject(greenpen);
   for(i=1;i<= 1 + samps/2;i++) {
   	if(ptr == NULL) break;  // No more data
      if(j>w+x)break;  // Ran out of plot pixels
   	dc.MoveTo(j,y+h);
   	dc.LineTo(j,y+h-(int)(fabs(ptr->mag)*Yscale));
      ptr=ptr->next;
      j= x + (int)(Xscale*(double)i);
      if(j<x+1) j=x+1;                      
      }
   dc.SelectObject(heavyblack);
	dc.MoveTo(x,y+textHeight);
   dc.LineTo(x,y+h);
   int centerY = y + textHeight +(h-textHeight)/2;
   int ticLength = 6;
   dc.MoveTo(x,y+h);
   dc.LineTo(x+w,y+h);
   dc.RestorePen();
   // Write Y Tic Marks
   dc.MoveTo(x,y+textHeight);
   dc.LineTo(x+ticLength,y+textHeight);
   dc.MoveTo(x,centerY);
   dc.LineTo(x+ticLength,centerY);
   dc.MoveTo(x,centerY-(h-textHeight)/4);
   dc.LineTo(x+ticLength,centerY-(h-textHeight)/4);
   dc.MoveTo(x,centerY+(h-textHeight)/4);
   dc.LineTo(x+ticLength,centerY+(h-textHeight)/4);
   // Write X Tic Marks
   dc.MoveTo(x+w/2,y+h);
   dc.LineTo(x+w/2,y+h-ticLength);
   dc.MoveTo(x+w,y+h);
   dc.LineTo(x+w,y+h-ticLength);
   dc.MoveTo(x+w/4,y+h);
   dc.LineTo(x+w/4,y+h-ticLength);
   dc.MoveTo(x+3*w/4,y+h);
   dc.LineTo(x+3*w/4,y+h-ticLength);
//   sprintf(buf," %.4f V/Div",max/4);
//   dc.TextOut(x+size.cx,y - textHeight,buf,-1);
   dc.TextOut(x+size.cx,y - textHeight," Normalized",-1);
   sprintf(buf," %.0f Hz/Div",samprate/8);
   dc.TextOut(x+size.cx,y,buf,-1);
   }  // End PlotGraph()
// GetFreq
double
TELF_FFTMDIChild::GetFreq(int sampnum,int samps,int chan)
{
double /*fc,*/ f;    

// This function calculates a frequency from a fft matrix of sampnums
// It cannot be used to calculate a frequency from a delay tap.
if(chan > 3 || chan < 0) return 0; //fail
   if(sampnum <= (samps/2) + 1) {
   	if((chan == 0 && !application->eptr->above0) ||      // below
      	(chan == 1 && !application->eptr->above1) ||
         (chan == 2 && !application->eptr->above2) ||
         (chan == 3 && !application->eptr->above3))
		f = ((double)sampnum-1)*samprate/(double)samps;
      else           // above
		f = /*fc -*/ ((double)sampnum-1)*samprate/(double)samps; }

   else { 
   	if((chan == 0 && !application->eptr->above0) ||      // below
      	(chan == 1 && !application->eptr->above1) ||
         (chan == 2 && !application->eptr->above2) ||
         (chan == 3 && !application->eptr->above3))
   		f = ((double)samps - (double)sampnum+1)*
   		samprate/(double)samps;
   	else                                                // above
   		f = /*fc - */((double)samps - (double)sampnum+1)*
   		samprate/(double)samps;     }
   return f;
} // End Getfreq

// LoadSamps();
double*
TELF_FFTMDIChild::LoadSamps(int chan)
{
double* head;
int n,m;
double logn;
string linetext;

if(chan > 3 || chan < 0) return NULL;

if(chan == 0) head = inputptr->fftin0ptr;
if(chan == 1) head = inputptr->fftin1ptr;
if(chan == 2) head = inputptr->fftin2ptr;
if(chan == 3) head = inputptr->fftin3ptr;
n = inputptr->fftsampsin +1;
if(chan == 0){
	ch0samps = n - 1;
   logn = log(ch0samps+1)/log(2);   /* The samps + 1 fixes bug in (int) */
	m=(int)logn;
   ch0FFTsamps=(int)pow(2,m);  }  // Samps usable by FFT
if(chan == 1) {
	ch1samps = n - 1; ;
   logn = log(ch1samps+1)/log(2);   /* The samps + 1 fixes bug in (int) */
	m=(int)logn;
   ch1FFTsamps=(int)pow(2,m);  }  // Samps usable by FFT  
if(chan == 2){
	ch2samps = n - 1;
   logn = log(ch2samps+1)/log(2);   /* The samps + 1 fixes bug in (int) */
	m=(int)logn;
   ch2FFTsamps=(int)pow(2,m);  }  // Samps usable by FFT
if(chan == 3) {
	ch3samps = n - 1; ;
   logn = log(ch3samps+1)/log(2);   /* The samps + 1 fixes bug in (int) */
	m=(int)logn;
   ch3FFTsamps=(int)pow(2,m);  }  // Samps usable by FFT

return head;
}
// Paint()
void
TELF_FFTMDIChild::Paint(TDC& dc, bool, TRect&)
{
  // Background  & Font Setup
  TSize size;
  
  dc.SaveDC();
  dc.SetBkMode(OPAQUE);
  dc.SetBkColor(TColor(213,210,198));   // MS - Grey
  dc.SetTextColor(TColor(0,0,0));
  TFont* font = new TFont(&LabelFontRec);
  dc.SelectObject(*font);
  dc.GetTextExtent("Test Message",27,size);
  textHeight = size.cy;
	// Create the grey background
/*  dc.TextRect(leftStartX, editStartY
  		,editStartX, editStartY + editHeight);
  dc.TextRect(leftStartX, editStartY + editHeight + textHeight
  		,editStartX + editWidth, textHeight);
  dc.TextRect(leftStartX , textStartY
  		,editStartX + editWidth, textHeight);  */
   // Resize the Edit Control to match the font size
	ELF_FFTEditCntl->GetRect(frmtRect);
   frmtRect.bottom = frmtRect.top + 18*textHeight;
   ELF_FFTEditCntl->SetRect(frmtRect);
// Update the Label text
  dc.SetBkMode(TRANSPARENT);
  dc.TextOut(leftStartX, textStartY
  		,"RadScope ELF FFT File: " , -1);
  dc.GetTextExtent("RadScope ELF FFT File: ", 22 , size);
  dc.TextOut(leftStartX + size.cx, textStartY
  		, TAutoString(ELF_FFTEditCntl->ELF_FFTFileStr) ,-1);
  if(ch0fftptr != NULL && fft_1complete) {
  		if(application->eptr->above0)       // carrier above
  			PlotGraph(dc,ch0fftptr,"Ch0 INV",leftStartX, editStartY,
      		plotWidth, editHeight/2);
      else                               // carrier below
  			PlotGraph(dc,ch0fftptr,"Ch0",leftStartX, editStartY,
      		plotWidth, editHeight/2);}
  if(ch1fftptr != NULL && fft_1complete)  {
  		if(application->eptr->above1)       // carrier above
  			PlotGraph(dc,ch1fftptr,"Ch1 INV",leftStartX +
         	plotWidth, editStartY,
      		plotWidth, editHeight/2);
      else                                // carrier below
  			PlotGraph(dc,ch1fftptr,"Ch1",leftStartX +
         	plotWidth, editStartY,
      		plotWidth, editHeight/2);}
  if(crossptr != NULL && fft_1complete)  {
  		if(application->eptr->above1)       // carrier above
  			PlotGraph(dc,crossptr,"4 X INV",leftStartX +
         	2*plotWidth, editStartY,
      		plotWidth, editHeight/2);
      else                                // carrier below
  			PlotGraph(dc,crossptr,"4 X",leftStartX +
         	2*plotWidth, editStartY,
      		plotWidth, editHeight/2);}
  if(ch2fftptr != NULL && fft_1complete) {
  		if(application->eptr->above2)       // carrier above
  			PlotGraph(dc,ch2fftptr,"Ch2 INV",leftStartX, editStartY + editHeight/2,
      		plotWidth, editHeight/2);
      else                               // carrier below
  			PlotGraph(dc,ch2fftptr,"Ch2",leftStartX, editStartY + editHeight/2,
      		plotWidth, editHeight/2);}
  if(ch3fftptr != NULL && fft_1complete)  {
  		if(application->eptr->above3)       // carrier above
  			PlotGraph(dc,ch3fftptr,"Ch3 INV",leftStartX +
         	plotWidth, editStartY + editHeight/2,
      		plotWidth, editHeight/2);
      else                                // carrier below
  			PlotGraph(dc,ch3fftptr,"Ch3",leftStartX +
         	plotWidth, editStartY + editHeight/2,
      		plotWidth, editHeight/2);}
  if(sumptr != NULL && fft_1complete)  {
  		if(application->eptr->above3)       // carrier above
  			PlotGraph(dc,sumptr,"4 + INV",leftStartX +
         	2*plotWidth, editStartY + editHeight/2,
      		plotWidth, editHeight/2);
      else                                // carrier below
  			PlotGraph(dc,sumptr,"4 +",leftStartX +
         	2*plotWidth, editStartY + editHeight/2,
      		plotWidth, editHeight/2);}
  dc.TextOut(leftStartX, editStartY + editHeight
  		,"Msg :",-1);
  dc.GetTextExtent("Msg :", 5 , size);
  dc.TextOut(leftStartX + size.cx, editStartY + editHeight
  		, ELF_FFTEditCntl->MessageStr.c_str() ,-1);
//  dc.TextOut(rect.right-size.cx-5, rect.bottom-size.cy,"",27);
//  dc.TextOut(rect.right-size.cx-5, rect.bottom-size.cy,
//  	"Test Message",-1);
   dc.RestoreFont();
   delete font;
	dc.RestoreDC();
}

// EvExitSizeMove()      override to correct lost focus bug
void
TELF_FFTMDIChild::EvExitSizeMove()
{
 ELF_FFTEditCntl ->SetFocus();
}
// EvSize()
void
TELF_FFTMDIChild::EvSize(UINT sizeType,TSize& size)
{
TMDIChild::EvSize(sizeType,size);
if(sizeType == SIZENORMAL || sizeType == SIZEFULLSCREEN){
//	this->Invalidate(true);
   }
}
//  CanClear()  Override to fix bug on initial setup

bool
TELF_FFTMDIChild::CanClear()
{
if(canclose == false) return (false);
return(true);
}
// CanClose()
bool
TELF_FFTMDIChild::CanClose()
{
if(canclose == false){
   ELF_FFTEditCntl->EnableWindow(true);
   ELF_FFTEditCntl->BringWindowToTop();
   ELF_FFTEditCntl->SetFocus();
 	if(!ELF_FFTEditCntl->CanClose()) return (false); }

//canclose = true;
return(true);
}
// EvClose()
void
TELF_FFTMDIChild::EvClose()
{
if(!closepending) {
	TEditMDIClient* client = TYPESAFE_DOWNCAST(Parent,TEditMDIClient);
   CHECK(client);
	TMDIChild* child = TYPESAFE_DOWNCAST(this,TMDIChild);
   CHECK(child);
   ELF_FFTEditCntl->EnableWindow(true);
   ELF_FFTEditCntl->SetFocus();
   client -> CloseThis(child); }
closepending = true;
}
//  CloseThis()
void
TELF_FFTMDIChild::CloseThis()
{
if(!closepending) {
	TEditMDIClient* client = TYPESAFE_DOWNCAST(Parent,TEditMDIClient);
   CHECK(client);
	TMDIChild* child = TYPESAFE_DOWNCAST(this,TMDIChild);
   CHECK(child);
   client -> CloseThis(child); }
closepending = true;
}
// CmSaveText().  Save text of edit control to a file.
//
void TELF_FFTMDIChild::CmSaveText()
{
  ELF_FFTEditCntl->SaveELF_FFT();
}
//
// CmFileNew() Clear the window
//
void TELF_FFTMDIChild::CmFileNew()
{
	ELF_FFTEditCntl->NewFile();
   ELF_FFTEditCntl->EnableWindow(false);
   canclose = true;
//   ELF_FFTEditCntl->ELF_FFTFileStr = "<None>";
   ELF_FFTEditCntl->ValidDataStr = "  <None>";
//   enterdata->SetButton(true);
   UpdateTextFields();
}
//
// CmELF_FFTOpen().  retore text of edit control from a file.
//
/* void TELF_FFTMDIChild::CmELF_FFTOpen()
{
//  ELF_FFTEditCntl->Open();
//  enterdata->SetButton(false);
  UpdateTextFields();
}    */
//TEditMDIChild::CeELF_FFT();
/* void
TELF_FFTMDIChild::CeELF_FFTOpen(TCommandEnabler& ce)
{
	ce.Enable(fft_1open);
}      */
//
// UpdateTextFields(). Updates text field status & controls flow.
//
void
TELF_FFTMDIChild::UpdateTextFields()
{
  char buf[InputTextLen+1] = "";
  repaint = false;     // Local bool

  // make sure all pending messages are processed first
  //
  GetApplication()->PumpWaitingMessages();

  // Repaint if save
  if(ELF_FFTEditCntl->GetLastKBOpStr()=="Save") repaint=true;
  // Reset if Cancel Open
//  if(ELF_FFTEditCntl->GetLastKBOpStr()=="Cancel") {
 // 		enterdata->SetButton(true);
//      opendata->SetButton(true);
//      newdata->SetButton(false);
//	}
  // Reset if new or Open
  if(ELF_FFTEditCntl->GetLastKBOpStr()=="New"
       || ELF_FFTEditCntl->GetLastKBOpStr()=="Open"){
  	canclose = true;
   recheckline = false;
   editcomplete = false;
   recheckall = false;
   repaint=true;
   prevLine = 0;
//   DeleteEditObj();
   if(ELF_FFTEditCntl->GetLastKBOpStr()=="New") {
//   	enterdata->SetButton(true);
      ELF_FFTEditCntl->EnableWindow(false);
      fft_1open = true;}
   if(ELF_FFTEditCntl->GetLastKBOpStr()=="Open")
   	ELF_FFTEditCntl->EnableWindow(true);
   }
  // get the line that the caret is currently on.
  //

  ePos = ELF_FFTEditCntl->GetLineIndex(-1);       // TRichEdit Compatable
  curLine = ELF_FFTEditCntl->GetLineFromPos(ePos);
  if(curLine > 0) ELF_FFTEditCntl->fft_1clearenable = true;
    if(curLine != prevLine && prevLine <15 &&
  			!editcomplete && !recheckall) {
  		ELF_FFTEditCntl->GetLine(buf, 40 , prevLine);
  		curLine = CheckData(curLine,prevLine);
      if(curLine == prevLine) {
      	recheckline = true; // failed CheckData
         ELF_FFTEditCntl->undoenable = false;
         editcomplete = false;}
      else {
      	if(recheckline){
         	recheckline = false;
            editcomplete = false;  }
  			ELF_FFTEditCntl->EmptyUndoBuffer();
         ELF_FFTEditCntl->undoenable = false;
         }
  }

  itoa(curLine, buf, 10);
  if(debug)CurLineNbrText->SetText(buf);

  if((atoi(buf)>=15 && !editcomplete && !recheckall && !recheckline)
  		|| (prevLine != curLine && prevLine <15
      && !recheckline && (editcomplete || recheckall)))
  {
   editcomplete = true;
   repaint = true;
//   CheckAllData();
/*  	if(editcomplete) {
      recheckall = false;
      repaint = true;
      }
   else {
   	recheckall = true;
      editcomplete = false;
      // The next two lines Prevent Double Edit
		ePos = ELF_FFTEditCntl->GetLineIndex(-1);
  		curLine = ELF_FFTEditCntl->GetLineFromPos(ePos);
      }  */
   }
   prevLine = curLine;       
/*   if(editcomplete && atoi(buf) < 15 && !fft_1complete){
   	ELF_FFTEditCntl->MessageStr = "Enter More Data";
   	repaint = true;
   	editcomplete = false;
   	ELF_FFTEditCntl->ValidDataStr = "     <None>";}    */
   if(recheckline && (!editcomplete || !recheckall)){
   		ELF_FFTEditCntl->MessageStr = "Line Check Data";
         repaint = true;}
/*   else 	if(ELF_FFTEditCntl->MessageStr != "Enter More Data" &&
   			!editcomplete && !recheckall ) {
   	ELF_FFTEditCntl->MessageStr = "Enter More Data";
      ELF_FFTEditCntl->ValidDataStr = "     <None>";
      repaint = true;}       */
   if(recheckall) repaint = true;
   if(editcomplete && !fft_1enable && !fft_1complete) {
   	fft_1enable = true;
      recheckall = false;
      recheckline = false;
      repaint = true;
		}

   if(fft_1enable && !editcomplete &&!fft_1complete){
    	fft_1enable = false;
      }

/*   if(fft_1enable && !fft_1complete) {
   	repaint = true;
   	ELF_FFTEditCntl->MessageStr = "Ready To Generate Simulation";}  */

  itoa(ELF_FFTEditCntl->GetNumLines(), buf, 10);
  if(debug)NbrLinesText->SetText(buf);

  ELF_FFTEditCntl->GetLine(buf, FirstNChars, curLine);
  if(debug)CurLineText->SetText(buf);

  itoa(ELF_FFTEditCntl->GetLineLength(curLine), buf, 10);
  if(debug)CurLineLenText->SetText(buf);

  FirstVisibleLineVal = ELF_FFTEditCntl->GetFirstVisibleLine();
  itoa(FirstVisibleLineVal, buf, 10);
  if(FirstVisibleLineVal != PrevVisLine || repaint ) {
  		Invalidate();       // Force Repaint of window
  		repaint = false; }
  PrevVisLine = FirstVisibleLineVal;
  if(debug)FirstVisibleLineText->SetText(buf);

  if (ELF_FFTEditCntl->IsModified()){
    if(debug)IsModifiedText->SetText("Yes");
    canclose = false; }
  else {
    if(debug)IsModifiedText->SetText("No");
    canclose = true; }

  if(debug)LastKBOpText->SetText(ELF_FFTEditCntl->LastKBOpStr.c_str());
  if(debug)ValidDataText->SetText(ELF_FFTEditCntl->ValidDataStr.c_str());

  ELF_FFTEditCntl->GetSelection(sPos, ePos);
  if (ePos > sPos && debug){
    ELF_FFTEditCntl->GetSubText(buf, sPos, min(ePos, sPos+(unsigned)FirstNChars));
    CurSelText->SetText(buf);}
  else if(debug) CurSelText->SetText("");
  itoa(LabelFontRec.lfHeight, buf, 10);
  if(debug)FontHeightText->SetText(buf);
}

// CheckAllData()
bool
TELF_FFTMDIChild::CheckAllData()
{
char bufr[200];
int line;

ELF_FFTEditCntl->ValidDataStr = "   <None>";
for(line = 0; line <= 11 ; line++) {
	ELF_FFTEditCntl->GetLine(bufr,InputTextLen,line);
   if(line+1 < 15) {
   	if(CheckData(line+1,line) == line){
   		ELF_FFTEditCntl->MessageStr = "All Check Data";
   		return (false);} //Bad Data Lines 0 - 13
   	}
   if(line+1 == 15){
      if(CheckData(0,line) == line){
      	ELF_FFTEditCntl->MessageStr = "All Check Data";
   		return (false);} //Bad Data on Line 14
      }
   }


return (true);
}
// CheckData()
int
TELF_FFTMDIChild::CheckData(uint line,uint prevline)
{
   char buf[45];
   string checkline;

   ELF_FFTEditCntl->GetLine(buf,44,prevline);
   checkline = buf;

   if(line>=12 || prevline >= 12) return(line);
   checkline.set_case_sensitive(0);   // Not Case Sensitive
   return (line);
}
// ErrorMessage()
void
TELF_FFTMDIChild::ErrorMessage(char& str)
{
   MessageBox( &str , "ERROR!", MB_OK);
}

