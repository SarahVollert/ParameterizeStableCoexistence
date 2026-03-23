function Plots_NetworkDiagram(A_sign,species_list)
%This function plots the network specified by A_sign with negative
%interactions represented by dotted lines and positive interactions with
%solid lines. species_list can be used to label the nodes. 

%find positive interactions
[row_positives,column_positives] = find(A_sign==1);

% create network vectors
G = digraph(A_sign,species_list,'omitselfloops');

%circle
figure;
h = plot(G,'EdgeColor','k','NodeColor','black','Layout','circle',...
    'MarkerSize',6,'LineWidth',1,'Interpreter','latex','NodeFontSize',11, ...
    'LineStyle',':','ArrowPosition',0.5,'ArrowSize',8);
%make positives solid lines
highlight(h,row_positives,column_positives,'LineStyle','-');

end