#include <iostream>
#include <stdio.h>
#include <string>
#include <algorithm>
#include <vector>
#include <sstream>

TGraphErrors* ObservedGraph(const char* type, std::vector<double> xArray, std::vector<double> yArray, std::vector<double> yErrArray)
{
    int typeID = -1;
    // 0: CLS
    // 1: CLB
    // 2: CLS+B

    if (std::string("CLS") == std::string(type)) typeID = 0;
    else if (std::string("CLB") == std::string(type)) typeID = 1;
    else if ((std::string("CLS+B") == std::string(type)) || (std::string("CLSPLUSB") == std::string(type))) typeID = 2;
    else {
        printf("invalid type!\n");
        exit(1);
    }

    TGraphErrors* graph = new TGraphErrors(static_cast<Int_t>(xArray.size()), &xArray.front(), &yArray.front(), 0, &yErrArray.front());
    TString pValueName = "CLs";
    if (typeID == 1) pValueName = "CLb";
    if (typeID == 2) pValueName = "CLs+b";
    TString name = pValueName + TString("_observed");
    TString title = TString("Observed ") + pValueName;
    graph->SetName(name);
    graph->SetTitle(title);
    graph->SetMarkerStyle(20);
    graph->SetLineWidth(2);

    if (typeID == 0) {
        graph->SetMarkerColor(kRed);
    }
    if (typeID == 1) {
        graph->SetMarkerColor(kBlue + 4);
        // graph->Draw("PL");
    }
    else if (typeID == 2) {
        graph->SetMarkerColor(kBlue);
        graph->SetLineStyle(3);
        // graph->Draw("PL");
    }

    return graph;
}

TMultiGraph* ExpectedGraph(std::vector<double> mu_values, std::vector<double> ExpCLsMedian, std::vector<double> ExpCLs1sigplus, std::vector<double> ExpCLs1sigminus, std::vector<double> ExpCLs2sigplus, std::vector<double> ExpCLs2sigminus)
{
    // create the graphs
    TGraph* g0 = new TGraph;
    TString pValueName = "CLs";
    g0->SetTitle(TString::Format("Expected %s - Median", pValueName.Data()));

    TGraphAsymmErrors* g1 = new TGraphAsymmErrors;
    g1->SetTitle(TString::Format("Expected %s #pm 1 #sigma", pValueName.Data()));

    TGraphAsymmErrors* g2 = new TGraphAsymmErrors;
    g2->SetTitle(TString::Format("Expected %s #pm 2 #sigma", pValueName.Data()));

    for (unsigned int i = 0; i < mu_values.size(); i++) {
        g0->SetPoint(i, mu_values.at(i), ExpCLsMedian.at(i));

        g1->SetPoint(i, mu_values.at(i), ExpCLsMedian.at(i));
        g1->SetPointEYlow(i, ExpCLs1sigminus.at(i)); // -1 sigma errorr
        g1->SetPointEYhigh(i, ExpCLs1sigplus.at(i)); // +1 sigma error

        g2->SetPoint(i, mu_values.at(i), ExpCLsMedian.at(i));
        g2->SetPointEYlow(i, ExpCLs2sigminus.at(i)); // -2 sigma errorr
        g2->SetPointEYhigh(i, ExpCLs2sigplus.at(i)); // +2 sigma error
    }

    TString name = "CLs" + TString("_expected");
    TString title = TString("CLs scan");
    TMultiGraph* graph = new TMultiGraph(name, title);

    // set the graphics options and add in multi graph
    // orderof adding is drawing order
    if (g2) {
        g2->SetFillColor(kYellow);
        graph->Add(g2, "3");
    }
    if (g1) {
        g1->SetFillColor(kGreen);
        graph->Add(g1, "3");
    }
    g0->SetLineStyle(2);
    g0->SetLineWidth(2);
    graph->Add(g0, "L");

    return graph;
}

void DrawPlots(TGraphErrors* GraphObservedCLs, TMultiGraph* GraphExpectedCLs, double conf = 0.9) {
    TCanvas* c = new TCanvas("c", "c", 696, 472);
    // Match the existing upper-limit PNGs used in the thesis exactly.
    // SetCanvasSize fixes the drawing area, excluding window decorations.
    c->SetCanvasSize(696, 392);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.10); // Leave room for the x-axis scientific multiplier.
    c->SetTopMargin(0.06);
    c->SetBottomMargin(0.18);
    c->cd();

    // Precision 3 uses pixel sizes: approximately 8.2 pt for axes and
    // 7.5 pt for annotations at the thesis insertion width of 0.49 textwidth.
    const double axis_text_size = 28.0;
    const double annotation_text_size = 25.5;

    //GraphObservedCLs->SetMaximum(1.2);

    // draw observed CLs first
    GraphObservedCLs->Draw("APL");
    TGraphErrors* gplot = GraphObservedCLs;
    gplot->GetHistogram()->SetTitle("");
    gplot->GetHistogram()->SetTitleSize(0.0);

    // draw Expected
    GraphExpectedCLs->Draw();

    // draw line for conf level
  //  GraphExpectedCLs->Draw();

    // draw line for conf level
    if (gplot) {
        double alpha = 1.0 - conf;
        double x1 = gplot->GetXaxis()->GetXmin();
        double x2 = gplot->GetXaxis()->GetXmax();
        TLine* line = new TLine(x1, alpha, x2, alpha);
        line->SetLineColor(kRed);
        line->Draw();
        // put axis labels
        gplot->GetXaxis()->SetTitle("B(B #rightarrow X_{s}#nu#bar{#nu})");
        gplot->GetYaxis()->SetTitle("CL_{s}");

        gplot->GetXaxis()->SetTitleFont(43);
        gplot->GetYaxis()->SetTitleFont(43);
        gplot->GetXaxis()->SetLabelFont(43);
        gplot->GetYaxis()->SetLabelFont(43);
        gplot->GetXaxis()->SetTitleSize(axis_text_size);
        gplot->GetYaxis()->SetTitleSize(axis_text_size);
        gplot->GetXaxis()->SetLabelSize(axis_text_size);
        gplot->GetYaxis()->SetLabelSize(axis_text_size);
        gplot->GetXaxis()->SetLabelOffset(0.008);
        gplot->GetYaxis()->SetLabelOffset(0.008);
        gplot->GetXaxis()->SetTitleOffset(1.10);
        gplot->GetYaxis()->SetTitleOffset(1.45);
        gplot->GetXaxis()->CenterTitle(false);
        gplot->GetYaxis()->CenterTitle(false);

        gplot->GetXaxis()->SetMaxDigits(2);
    }

    // draw observed CLs again
    GraphObservedCLs->Draw("PL");

    // draw legend
    // Four single-line entries inside the plot; keep text clear of the frame.
    TLegend* l = new TLegend(0.43, 0.64, 0.90, 0.93);
    l->SetTextFont(43);
    l->SetTextSize(annotation_text_size);
    l->SetMargin(0.12);
    l->SetBorderSize(0);
    l->AddEntry(GraphObservedCLs, "", "PEL"); 
    //l->AddEntry(GraphObservedCLs, "", "PEL");
    // loop in reverse order (opposite to drawing one)
    int ngraphs = GraphExpectedCLs->GetListOfGraphs()->GetSize();
    for (int i = ngraphs - 1; i >= 0; --i) {
        TObject* obj = GraphExpectedCLs->GetListOfGraphs()->At(i);
        TString lopt = "F";
        if (i == ngraphs - 1) lopt = "L";
        if (obj)  l->AddEntry(obj, "", lopt);
    }
    l->SetFillStyle(0); l->SetLineWidth(0);
    l->Draw();

    // Vertically separated annotation rows below the legend.
    TPaveText* pt_lumi = new TPaveText(0.48, 0.42, 0.95, 0.50, "NDC NB");
    pt_lumi->SetTextFont(63);
    pt_lumi->SetTextSize(annotation_text_size);
    pt_lumi->SetFillStyle(0);
    pt_lumi->SetLineWidth(0);
    pt_lumi->SetTextAlign(12);
    pt_lumi->SetMargin(0);
    pt_lumi->AddText("Belle II preliminary");
    pt_lumi->Draw();

    TPaveText* pt_MXs = new TPaveText(0.48, 0.51, 0.95, 0.61, "NDC NB");
    pt_MXs->SetTextFont(63);
    pt_MXs->SetTextSize(annotation_text_size);
    pt_MXs->SetFillStyle(0);
    pt_MXs->SetLineWidth(0);
    pt_MXs->SetTextAlign(12);
    pt_MXs->SetMargin(0);
    // Same integral-symbol scaling used in THStack_plot_Jpsi_vs_nominal.c.
    pt_MXs->AddText("#scale[0.7]{#int} L dt = 365.4 fb^{-1}");
    pt_MXs->Draw();

    TPaveText* pt_range = new TPaveText(0.48, 0.33, 0.95, 0.41, "NDC NB");
    pt_range->SetTextFont(63);
    pt_range->SetTextSize(annotation_text_size);
    pt_range->SetFillStyle(0);
    pt_range->SetLineWidth(0);
    pt_range->SetTextAlign(12);
    pt_range->SetMargin(0);
    pt_range->AddText("0.0 < M_{Xs} < 0.6 GeV/c^{2}");
    pt_range->Draw();

    // redraw the axis
    if (gPad) gPad->RedrawAxis();

    c->Modified();
    c->Update();
    c->SaveAs("CLs.png");
}

void ReadTxt(bool IsItFreq, std::vector<double>* mu_values, std::vector<double>* ObsCLss,
    std::vector<double>* ObsCLsErrors, std::vector<double>* ObsCLbs, std::vector<double>* ObsCLbErrors,
    std::vector<double>* ObsCLsPlusbs, std::vector<double>* ObsCLsPlusbErrors, std::vector<double>* ExpCLsMedian,
    std::vector<double>* ExpCLs1sigplus, std::vector<double>* ExpCLs1sigminus, std::vector<double>* ExpCLs2sigplus,
    std::vector<double>* ExpCLs2sigminus) {

    for (int i = 0; i < 101; i++) {
        std::ostringstream streamObj;
        streamObj << std::fixed;
        streamObj << std::setprecision(1);

        std::string fname;
        double mu = i * 0.2;
        streamObj << mu;
        if (IsItFreq) fname = "CLs_freq_" + streamObj.str() + ".txt";
        else fname = "CLs_hyb_" + streamObj.str() + ".txt";

        FILE* fp;
        fp = fopen(fname.c_str(), "r");

        double temp_ObsCLs;
        double temp_ObsCLsError;
        double temp_ObsCLb;
        double temp_ObsCLbError;
        double temp_ObsCLsPlusb;
        double temp_ObsCLsPlusbError;

        double temp_ExpCLsMedian;
        double temp_ExpCLs1sigplus;
        double temp_ExpCLs1sigminus;
        double temp_ExpCLs2sigplus;
        double temp_ExpCLs2sigminus;

        fscanf(fp, "expected CLs median: %lf\n", &temp_ExpCLsMedian);
        fscanf(fp, "expected CLs +1sigma: %lf\n", &temp_ExpCLs1sigplus);
        fscanf(fp, "expected CLs -1sigma: %lf\n", &temp_ExpCLs1sigminus);
        fscanf(fp, "expected CLs +2sigma: %lf\n", &temp_ExpCLs2sigplus);
        fscanf(fp, "expected CLs -2sigma: %lf\n", &temp_ExpCLs2sigminus);
        fscanf(fp, "observed CLs central value: %lf\n", &temp_ObsCLs);
        fscanf(fp, "observed CLs error: %lf\n", &temp_ObsCLsError);
        fscanf(fp, "observed CLb central value: %lf\n", &temp_ObsCLb);
        fscanf(fp, "observed CLb error: %lf\n", &temp_ObsCLbError);
        fscanf(fp, "observed CLs+b central value: %lf\n", &temp_ObsCLsPlusb);
        fscanf(fp, "observed CLs+b error: %lf\n", &temp_ObsCLsPlusbError);

        fclose(fp);

        mu_values->push_back(mu);

        ObsCLss->push_back(temp_ObsCLs);
        ObsCLsErrors->push_back(temp_ObsCLsError);
        ObsCLbs->push_back(temp_ObsCLb);
        ObsCLbErrors->push_back(temp_ObsCLbError);
        ObsCLsPlusbs->push_back(temp_ObsCLsPlusb);
        ObsCLsPlusbErrors->push_back(temp_ObsCLsPlusbError);

        ExpCLsMedian->push_back(temp_ExpCLsMedian);
        ExpCLs1sigplus->push_back(temp_ExpCLs1sigplus);
        ExpCLs1sigminus->push_back(temp_ExpCLs1sigminus);
        ExpCLs2sigplus->push_back(temp_ExpCLs2sigplus);
        ExpCLs2sigminus->push_back(temp_ExpCLs2sigminus);
    }
}

double GetCrossPoint(std::vector<double> x_values, std::vector<double> y_values, double conf = 0.9) {
    double lowest_maximum = 1.0; // just above alpha
    double lowest_maximum_x_value = -1;
    double highest_minimum = 0.0; // just below alpha
    double highest_minimum_x_value = -1;

    double alpha = 1.0 - conf;

    for (unsigned int i = 0; i < x_values.size(); i++) {
        if ((lowest_maximum > y_values.at(i)) && (y_values.at(i) > alpha)) {
            lowest_maximum_x_value = x_values.at(i);
            lowest_maximum = y_values.at(i);
        }
        if ((highest_minimum < y_values.at(i)) && (y_values.at(i) < alpha)) {
            highest_minimum_x_value = x_values.at(i);
            highest_minimum = y_values.at(i);
        }
    }

    return lowest_maximum_x_value + (alpha - lowest_maximum) * (highest_minimum_x_value - lowest_maximum_x_value) / (highest_minimum - lowest_maximum);
}

void ReadCLsTextFile_CWR(){

	std::vector<double> mu_values;
	std::vector<double> ObsCLss;
	std::vector<double> ObsCLsErrors;
	std::vector<double> ObsCLbs;
	std::vector<double> ObsCLbErrors;
	std::vector<double> ObsCLsPlusbs;
	std::vector<double> ObsCLsPlusbErrors;

    std::vector<double> ExpCLsMedian;
    std::vector<double> ExpCLs1sigplus;
    std::vector<double> ExpCLs1sigminus;
    std::vector<double> ExpCLs2sigplus;
    std::vector<double> ExpCLs2sigminus;

    // read txt files
    ReadTxt(true, &mu_values, &ObsCLss,
        &ObsCLsErrors, &ObsCLbs, &ObsCLbErrors,
        &ObsCLsPlusbs, &ObsCLsPlusbErrors, &ExpCLsMedian,
        &ExpCLs1sigplus, &ExpCLs1sigminus, &ExpCLs2sigplus,
        &ExpCLs2sigminus);

    // convert to BR
    const double mu_to_BR = 1.0;
    std::vector<double> BR_values;
    for (int i = 0; i < mu_values.size(); i++) BR_values.push_back(mu_to_BR * mu_values.at(i));

    // get graphs
    TGraphErrors* GraphObservedCLs = ObservedGraph("CLS", BR_values, ObsCLss, ObsCLsErrors);
    TGraphErrors* GraphObservedCLb = ObservedGraph("CLB", BR_values, ObsCLbs, ObsCLbErrors);
    TGraphErrors* GraphObservedCLsplusb = ObservedGraph("CLS+B", BR_values, ObsCLsPlusbs, ObsCLsPlusbErrors);
    TMultiGraph* GraphExpectedCLs = ExpectedGraph(BR_values, ExpCLsMedian, ExpCLs1sigplus, ExpCLs1sigminus, ExpCLs2sigplus, ExpCLs2sigminus);

    // draw
    DrawPlots(GraphObservedCLs, GraphExpectedCLs);

    printf("Expected mu: %lf\n", GetCrossPoint(BR_values, ExpCLsMedian,0.9));
    printf("Observed mu: %lf\n", GetCrossPoint(BR_values, ObsCLss,0.9));

    printf("========= copy the below for the python code =========\n");
    printf("BR_values,ObsCLss,ObsCLsErrors,ExpCLsMedian,ExpCLs1sigplus,ExpCLs1sigminus,ExpCLs2sigplus,ExpCLs2sigminus\n");
    for (int i = 0; i < BR_values.size(); i++) {
        printf("%lf,", BR_values.at(i));
        printf("%lf,", ObsCLss.at(i));
        printf("%lf,", ObsCLsErrors.at(i));
        printf("%lf,", ExpCLsMedian.at(i));
        printf("%lf,", ExpCLs1sigplus.at(i));
        printf("%lf,", ExpCLs1sigminus.at(i));
        printf("%lf,", ExpCLs2sigplus.at(i));
        printf("%lf\n", ExpCLs2sigminus.at(i));
    }
}
